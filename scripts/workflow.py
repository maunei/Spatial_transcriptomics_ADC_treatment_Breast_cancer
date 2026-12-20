#!/usr/bin/env python3
# Codex | 2026-12-20 10:21 Montréal | Portable workflow and Slurm dependencies, Python 3.9+
"""Plan or launch the numbered jobs. No third-party modules needed for setup."""
# Codex | 2026-12-20 13:42 Montréal | Preflight independent registration runs
import argparse
import os
from pathlib import Path
import re
import shlex
import subprocess
import sys
import uuid
from datetime import datetime

ROOT = Path(__file__).resolve().parents[1]
NAMES = ('base', 'clinical', 'network', 'pathways', 'ranks', 'external',
         'comparison', 'archives', 'spatial', 'registration', 'pilot')
NEEDS = ((), (0,), (0,), (2,), (2,), (0,), (1, 3, 4, 5), (0,), (7,), (7,), (0,))
ROUTES = {'clinical': (0, 1), 'tables': tuple(range(7)), 'spatial': (0, 7, 8, 9),
          'pilot': (0, 10), 'all': tuple(range(11))}
KEYS = {'input_dir', 'results_dir', 'software_dir', 'logs_dir', 'bin_dir',
        'slurm_account', 'partition', 'notify_email', 'modules'}

def label(n):
    return f'{n:02}_{NAMES[n]}'

def read_settings(path):
    """Flat YAML subset. Values are literal strings, never shell commands."""
    values = {}
    for i, line in enumerate(path.read_text(encoding='utf-8').splitlines(), 1):
        line = line.strip()
        if not line or line.startswith('#'):
            continue
        key, sep, value = line.partition(':')
        value = value.strip()
        if not sep or key not in KEYS or key in values:
            raise ValueError(f'{path.name} line {i} has an unknown or duplicate key')
        if len(value) >= 2 and value[0] == value[-1] and value[0] in "\"'":
            value = value[1:-1]
        pattern = r'[A-Za-z0-9_./@+ -]*' if key.endswith('_dir') or key == 'modules' else r'[A-Za-z0-9_.@+-]*'
        if not re.fullmatch(pattern, value) or value.startswith('-'):
            raise ValueError(f'{path.name} line {i} needs a plain literal value')
        values[key] = value
    return values

def settings():
    cfg = read_settings(ROOT/'settings.yaml')
    local = Path(os.environ.get('WORKFLOW_SETTINGS', ROOT/'settings.local.yaml'))
    if local.exists() or 'WORKFLOW_SETTINGS' in os.environ:
        cfg.update(read_settings(local))
    if set(cfg) != KEYS:
        raise ValueError('Incomplete settings.yaml')
    for key in KEYS:
        if key.endswith('_dir'):
            if not cfg[key] and key == 'bin_dir':
                continue
            if '..' in Path(cfg[key]).parts:
                raise ValueError(f'Use an absolute location instead of .. in {key}')
            if not cfg[key]:
                raise ValueError(f'Empty {key}')
            cfg[key] = str((ROOT/cfg[key]).resolve())
    if len(set(cfg[k] for k in ('input_dir','results_dir','logs_dir','software_dir'))) != 4:
        raise ValueError('Use different directories for inputs, results, logs and software')
    if cfg['notify_email'] and not re.fullmatch(r'[^@]+@[^@]+', cfg['notify_email']):
        raise ValueError('Check notify_email')
    if any(m.startswith('-') for m in cfg['modules'].split()):
        raise ValueError('Supply module names only')
    return cfg

def sequence(route):
    steps = ROUTES[route] if route in ROUTES else (int(route),)
    for n in steps:
        # Avoid two jobs fetching or staging B01 when the entire workflow runs.
        deps = (7,) if n == 10 and 7 in steps else NEEDS[n]
        yield n, [d for d in deps if d in steps]

def job_command(n, cfg, dependencies, fetch, run_id):
    cmd = ['sbatch', '--parsable', '--chdir='+str(ROOT),
           '--output='+str(Path(cfg['logs_dir'])/'%x_%j.out')]
    for key, option in [('slurm_account','--account'), ('partition','--partition'),
                        ('notify_email','--mail-user')]:
        if cfg[key]:
            cmd.append(option+'='+cfg[key])
    if not cfg['notify_email']:
        cmd.append('--mail-type=NONE')
    if dependencies:
        cmd.extend(['--kill-on-invalid-dep=yes','--dependency=afterok:'+':'.join(dependencies)])
    cmd.append(f'jobs/{label(n)}.sbatch')
    cmd.extend(['--run-id', run_id])
    if fetch and n in (7, 10):
        cmd.append('--download-slides')
    return cmd

def run_step(n, cfg, fetch, batch_file=''):
    env = os.environ.copy()
    env.update({k.upper(): v for k,v in cfg.items() if k.endswith('_dir')})
    env.update(WORKFLOW_MODULES=cfg['modules'], FETCH_SLIDES=str(int(fetch)), TZ='America/Toronto')
    subprocess.run(['bash','scripts/step.sh',label(n),batch_file],check=True,env=env)

def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('mode', choices=['plan','local','submit','execute'])
    parser.add_argument('route',choices=list(ROUTES)+[f'{i:02}' for i in range(len(NAMES))])
    parser.add_argument('--download-slides',action='store_true', help='Allow large Zenodo downloads in steps 07 or 10')
    parser.add_argument('--run-id',help='Reuse an identifier to retry an individual step')
    parser.add_argument('--batch-file',default='',help=argparse.SUPPRESS)
    args=parser.parse_args()
    os.chdir(ROOT)
    cfg=settings()
    if args.run_id and not re.fullmatch(r'[A-Za-z0-9][A-Za-z0-9_.-]{0,79}',args.run_id):
        parser.error('Invalid run ID')
    if args.route=='06' and not args.run_id and args.mode!='plan':
        parser.error('Pass --run-id with the value recorded by steps 01, 03, 04 and 05')
    if args.run_id and args.route in ROUTES and args.mode!='plan':
        parser.error('Use --run-id only to retry one numbered step')
    run_id=args.run_id or ('PREVIEW' if args.mode=='plan' else
                           datetime.utcnow().strftime('%Y%m%dT%H%M%SZ-')+uuid.uuid4().hex[:10])
    os.environ['WORKFLOW_RUN_ID']=run_id
    print('Run ID',run_id,flush=True)
    if args.mode=='execute':
        if not args.route.isdigit() or not args.batch_file:
            parser.error('execute is reserved for the numbered batch files')
        run_step(int(args.route),cfg,args.download_slides,args.batch_file)
        return
    steps=list(sequence(args.route))
    if args.download_slides and not any(n in (7,10) for n,_ in steps):
        parser.error('This route does not use slides')
    if args.mode!='plan':
        required=set()
        for n,_ in steps:
            required.update({1:[2],3:[4],4:[2,5,6],6:[2,4]}.get(n,[]))
        missing=[f'mmc{k}.xlsx' for k in sorted(required) if not (Path(cfg['input_dir'])/f'mmc{k}.xlsx').is_file()]
        if missing:
            parser.error('Place these original workbooks in input_dir first: '+', '.join(missing))
        if not args.download_slides and any(n in (7,10) for n,_ in steps):
            import csv
            with (ROOT/'config/slides.tsv').open() as fp:
                rows=csv.DictReader((row for row in fp if not row.startswith('#')),delimiter='\t')
                base=Path(cfg['input_dir'])
                for row in rows:
                    if row['slide']!='B01' and not any(n==7 for n,_ in steps):
                        continue
                    if not (base/row['file']).is_file() and not (base/'slides'/row['slide']).is_dir():
                        parser.error('Missing '+row['file']+'. Supply archives or explicitly use --download-slides.')
        if any(n==9 for n,_ in steps) and not args.download_slides:
            import csv
            base=Path(cfg['input_dir'])
            def records(name):
                with (ROOT/'config'/(name+'.tsv')).open() as fp:
                    return list(csv.DictReader((line for line in fp if not line.startswith('#')),delimiter='\t'))
            archives={r['slide']:base/r['file'] for r in records('slides')}
            for row in records('registration'):
                code=row['slide']
                folder=base/'registration'/code
                if args.route=='09' and not (base/'slides'/code).is_dir():
                    parser.error('Run step 07 first. Missing staged slide '+code)
                if folder.exists() and not (folder/Path(row['member']).name).is_file():
                    parser.error('Incomplete registration directory for '+code)
                if not folder.exists() and not archives[code].is_file():
                    parser.error('Registration needs '+archives[code].name+' or its staged registration files')
        Path(cfg['logs_dir']).mkdir(parents=True,exist_ok=True)
    ids={}
    for n,deps in steps:
        script=ROOT/'jobs'/(label(n)+'.sbatch')
        if not script.is_file():
            raise FileNotFoundError(script)
        if args.mode=='local':
            run_step(n,cfg,args.download_slides)
            continue
        cmd=job_command(n,cfg,[ids[i] for i in deps],args.download_slides,run_id)
        if args.mode=='plan':
            print(shlex.join(cmd))
            ids[n]=f'JOB_{n:02}'
        else:
            result=subprocess.check_output(cmd,text=True).strip().split(';')[0]
            if not result.isdecimal():
                raise ValueError(f'Check squeue before retrying {label(n)}. Unexpected sbatch output')
            ids[n]=result
            print(f'{label(n)}  {result}',flush=True)
    if args.mode=='submit':
        print('Submitted. Monitor with squeue -j '+','.join(ids.values()))
        print('Check completion with sacct -X -j '+','.join(ids.values())+' --format=JobID,State,ExitCode')

if __name__=='__main__':
    try:
        main()
    except (OSError,ValueError,subprocess.CalledProcessError) as exc:
        sys.exit(str(exc))
