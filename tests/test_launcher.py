# Codex | 2026-12-20 10:25 Montréal | Portable launcher tests. No network or scheduler.
from pathlib import Path
from tempfile import TemporaryDirectory
import os
import sys
import unittest
import subprocess

ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'scripts'))
import workflow as wf
import receipts

class Launcher(unittest.TestCase):
    def test_routes_and_jobs(self):
        self.assertEqual(list(wf.sequence('pilot')),[(0,[]),(10,[0])])
        self.assertEqual(dict(wf.sequence('all'))[10],[7])
        self.assertEqual(dict(wf.sequence('tables'))[6],[1,3,4,5])
        self.assertEqual(list(wf.sequence('04')),[(4,[])])
        for route in wf.ROUTES:
            prior=set()
            for n,deps in wf.sequence(route):
                self.assertTrue(set(deps)<=prior)
                job=ROOT/'jobs'/(wf.label(n)+'.sbatch')
                self.assertIn(f'execute {n:02} ',job.read_text())
                subprocess.run(['bash','-n',str(job)],check=True)
                prior.add(n)
    def test_dry_run_and_download_guard(self):
        with TemporaryDirectory() as tmp:
            base=Path(tmp)
            cfg=base/'local.yaml'
            cfg.write_text(f'logs_dir: {base}/new logs\ninput_dir: {base}/absent\n')
            env={**os.environ,'WORKFLOW_SETTINGS':str(cfg)}
            def invoke(*args):
                return subprocess.run(['bash',str(ROOT/'setup_and_run_all.sh'),*args],
                        cwd=base,env=env,text=True,capture_output=True)
            plan=invoke('plan','all')
            self.assertEqual(plan.returncode,0,plan.stderr)
            self.assertEqual(plan.stdout.count('sbatch --parsable'),11)
            self.assertEqual(plan.stdout.count('--mail-type=NONE'),11)
            self.assertNotIn('--download-slides',plan.stdout)
            self.assertIn('afterok:JOB_01:JOB_03:JOB_04:JOB_05',plan.stdout)
            self.assertEqual(invoke('plan','all','--download-slides').stdout.count('--download-slides'),2)
            self.assertIn('Missing Patient_',invoke('local','pilot').stderr)
            # Codex | 2026-12-20 14:45 Montréal | Empty inputs are valid before automatic retrieval.
            self.assertEqual(invoke('plan','tables').stdout.count('sbatch --parsable'),7)
            self.assertIn('Pass --run-id',invoke('local','06').stderr)
            self.assertEqual(list(base.iterdir()),[cfg])
    def test_standalone_registration_inputs(self):
        with TemporaryDirectory() as tmp:
            base=Path(tmp)
            cfg=base/'local.yaml'
            cfg.write_text(f'logs_dir: {base}/logs\ninput_dir: {base}/data\n')
            def registration():
                return subprocess.run(['bash',str(ROOT/'setup_and_run_all.sh'),'local','09'],
                    cwd=base,env={**os.environ,'WORKFLOW_SETTINGS':str(cfg)},text=True,capture_output=True)
            self.assertIn('Run step 07 first',registration().stderr)
            (base/'data/slides/B01').mkdir(parents=True)
            self.assertIn('Registration needs',registration().stderr)
            (base/'data/registration/B01').mkdir(parents=True)
            self.assertIn('Incomplete registration',registration().stderr)
            self.assertFalse((base/'logs').exists())

    def test_settings(self):
        with TemporaryDirectory() as tmp:
            cfg=Path(tmp)/'config.yaml'
            for text in ['modules: $(echo bad)','wrong: option','partition: a\npartition: b','bin_dir: $HOME','modules: x;bad']:
                cfg.write_text(text)
                with self.assertRaises(ValueError):
                    wf.read_settings(cfg)
            values=wf.read_settings(ROOT/'settings.local.yaml.example')
            self.assertEqual(set(values),wf.KEYS)
            values.update(slurm_account='testgroup',partition='test',notify_email='reader'+'@'+'example.org')
            cmd=wf.job_command(2,values,['123'],False,'trial')
            self.assertIn('--account=testgroup',cmd)
            self.assertIn('--partition=test',cmd)
            self.assertNotIn('--mail-type=NONE',cmd)
            self.assertTrue(any(x.startswith('--mail-user=') for x in cmd))
    def test_mixed_or_modified_results(self):
        with TemporaryDirectory() as tmp:
            root=Path(tmp)
            for step in receipts.SOURCES:
                (root/step).mkdir()
                for name in receipts.FILES[step]:
                    (root/step/name).write_text(name)
                receipts.finish(root,step,'first')
            def collect():
                with TemporaryDirectory() as work:
                    receipts.collect(root,Path(work),'first')
            collect()
            receipts.finish(root,step,'second')
            with self.assertRaises(ValueError):collect()
            receipts.finish(root,step,'first')
            (root/step/name).write_text('changed')
            with self.assertRaises(ValueError):collect()
            receipts.begin(root,step)
            with self.assertRaises(ValueError):collect()

if __name__=='__main__':unittest.main()
