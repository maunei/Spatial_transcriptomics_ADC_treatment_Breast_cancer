# Codex | 2026-12-20 18:46 Montréal | Track S3 row checks and Figure 5B
# Codex | 2026-12-20 10:24 Montréal | Check run identity and content before combining stages
# Codex | 2026-12-20 14:46 Montréal | Include Table S2 and Figure 5A comparisons
import hashlib
import json
import os
from pathlib import Path
import sys

FILES = {
    '01_clinical': ['clinical.json', 'curve_agreement.json', 'survival_scenarios.png'],
    '03_pathways': ['gene_audit.json','gene_adjustments.csv','egfr_coordinates.csv', 'pathways.csv', 'dates.csv'],
    '04_ranks': ['lists.csv'] + [f'{g}_{kind}.csv' for g in ('Positive','Low')
                                for kind in ('ranks','alphabetical','omissions','stability')],
    '05_external': ['external_plot.csv', 's8.json'],
    '06_comparison': ['comparison.json','tie_sensitivity.json','staining_wald.csv','figure5a.csv','figure5b.csv','figure5b.png','measurements.png',
                      'contributions.png','ranks.png','pathways.png'],
    '08_spatial': ['slides.csv','retention.csv','image_sensitivity.csv','whole_slide.csv'],
    '09_registration': ['registration.csv'],
    '10_pilot': ['pilot.json','pilot_smoothed.parquet'],
}
SOURCES = ('01_clinical','03_pathways','04_ranks','05_external')

def fingerprint(path):
    if not path.is_file() or path.stat().st_size == 0:
        raise ValueError(f'Missing or empty result {path.name}')
    return hashlib.sha256(path.read_bytes()).hexdigest()

def begin(root, step):
    # Invalidate the prior success before a retry, including if the retry fails.
    if step in FILES:
        (root/step/'run.json').write_text('{"state":"incomplete"}\n')

def finish(root, step, run_id):
    if step not in FILES:
        return
    folder=root/step
    record={'run_id':run_id, 'step':step, 'state':'complete',
            'sha256':{name:fingerprint(folder/name) for name in FILES[step]}}
    temp=folder/('.run-'+str(os.getpid())+'.tmp')
    temp.write_text(json.dumps(record,indent=2)+'\n')
    temp.replace(folder/'run.json')

def collect(root, work, run_id):
    for step in SOURCES:
        folder=root/step
        record=json.loads((folder/'run.json').read_text())
        if (record.get('state'),record.get('step'),record.get('run_id')) != ('complete',step,run_id):
            raise ValueError(f'Incomplete or different run in {step}. Check --run-id or rerun tables.')
        for name in FILES[step]:
            target=work/name
            with target.open('xb') as fp:
                fp.write((folder/name).read_bytes())
            if fingerprint(target)!=record['sha256'][name]:
                raise ValueError(f'Changed result in {step}: {name}')

if __name__=='__main__':
    root=Path(os.environ['RESULTS_DIR'])
    run_id=os.environ['WORKFLOW_RUN_ID']
    action,step=sys.argv[1:]
    if action=='begin':
        begin(root,step)
    elif action=='finish':
        finish(root,step,run_id)
    elif action=='collect':
        collect(root,Path(os.environ['OUTPUT_DIR']),run_id)
    else:
        sys.exit('Unknown receipt action')
