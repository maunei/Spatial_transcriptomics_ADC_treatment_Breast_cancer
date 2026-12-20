# Codex | 2026-12-20 08:42 Montréal | Verify original inputs before reading any results
import csv,gzip,hashlib,os,shutil,subprocess,sys,tarfile,tempfile
from pathlib import Path
root=Path(__file__).resolve().parents[1]
data=Path(os.environ.get('INPUT_DIR',root/'input')).resolve()
out=Path(os.environ.get('OUTPUT_DIR',root/'results')).resolve()
if not __debug__: raise RuntimeError('Run Python without optimization so all checks remain enabled')
def config(name):
    with (root/'config'/(name+'.tsv')).open() as fp:
        return list(csv.DictReader((r for r in fp if not r.startswith('#')),delimiter='\t'))
def sha(path):
    h=hashlib.sha256()
    with path.open('rb') as fp:
        for chunk in iter(lambda:fp.read(2**20),b''):h.update(chunk)
    return h.hexdigest()
# Codex | 2026-12-20 14:57 Montréal | Retrieve original workbooks without replacing user files.
def workbook(record):
    name=record['file']
    data.mkdir(parents=True,exist_ok=True)
    with tempfile.TemporaryDirectory(dir=data) as tmp:
        candidate=Path(tmp)/name
        print('Retrieving',name,flush=True)
        try:
            fetch(record['url'],candidate)
        except subprocess.CalledProcessError as error:
            raise RuntimeError(f'Could not download {name}. Retry or stage the original file from {record["url"]}') from error
        if sha(candidate)!=record['sha256']:
            raise ValueError(f'Publisher response for {name} does not match the original workbook. Nothing was installed. Check access and version.')
        # Parallel clinical and rank jobs can need S1 at the same time.
        try:
            os.link(candidate,data/name)
        except FileExistsError:
            pass  # verified() checks the winning copy below.
        except OSError as exc:
            raise RuntimeError(f'Cannot install {name} with a hard link. Choose a writable input_dir supporting hard links or stage the original from {record["url"]}.') from exc

def verified(name):
    r,=[r for r in config('inputs') if r['file']==name]
    path=data/name
    if name.endswith('.xlsx') and not path.exists():workbook(r)
    if not path.is_file():raise FileNotFoundError(f'Provide {name} from {r["url"]} in INPUT_DIR')
    if sha(path)!=r['sha256']:raise ValueError(f'Checksum differs for {name}. Check source and version.')
    return path
def fetch(url,path):
    if path.exists():return
    path.parent.mkdir(parents=True,exist_ok=True)
    partial=path.with_name(path.name+'.part')
    subprocess.run(['curl','--fail','--location','--retry','3','-C','-','-o',str(partial),url],check=True)
    partial.rename(path)
class Reader:
    def __init__(self,fp):
        self.fp=fp
        self.hash=hashlib.md5()
    def read(self,n=-1):
        chunk=self.fp.read(n)
        self.hash.update(chunk)
        return chunk
def members(code):
    table={r['member']:r['sha256'] for r in config('members') if r['slide']==code}
    assert len(table)==8
    return table
def validate_stage(code):
    path=data/'slides'/code
    for rel,h in members(code).items():
        if sha(path/rel)!=h:raise ValueError('Slide input changed '+code+' '+rel)
    return path
def stage(r):
    code=r['slide']
    base=data/'slides'
    base.mkdir(parents=True,exist_ok=True)
    if (base/code).exists():return validate_stage(code)
    file=data/r['file']
    if not file.exists():raise FileNotFoundError(f'Supply {file.name} or run fetch-slides')
    assert file.stat().st_size==int(r['bytes'])
    prefix='P-1S-R-3K-'+code+'-54-D/'
    expected=members(code)
    with tempfile.TemporaryDirectory(dir=base) as tmp, file.open('rb') as fp:
        reader=Reader(fp)
        dest=Path(tmp)/code
        with gzip.GzipFile(fileobj=reader,mode='rb') as gz,tarfile.open(fileobj=gz,mode='r|',bufsize=2**20) as archive:
            for m in archive:
                if not m.name.startswith(prefix):continue
                rel=m.name[len(prefix):]
                if rel not in expected:continue
                assert m.isfile() and 0<m.size<2**30 and '..' not in Path(rel).parts and not Path(rel).is_absolute()
                path=dest/rel
                path.parent.mkdir(parents=True,exist_ok=True)
                with path.open('xb') as target:shutil.copyfileobj(archive.extractfile(m),target,2**20)
                assert sha(path)==expected.pop(rel)
            while gz.read(2**20):pass
        assert not expected and reader.hash.hexdigest()==r['md5'],code
        dest.rename(base/code)
    print('Verified',code,flush=True)
if __name__=='__main__':
    mode=sys.argv[1]
    if mode=='fetch-workbooks':
        for record in config('inputs'):
            if record['file'].endswith('.xlsx'):
                verified(record['file'])
    elif mode in ('stage','fetch-slides'):
        table=config('slides')
        assert len(table)==16
        requested=sys.argv[2:] or [r['slide'] for r in table]
        for code in requested:
            r,=[r for r in table if r['slide']==code]
            # Codex | 2026-12-20 13:43 Montréal | Registration also needs the original archive.
            if mode=='fetch-slides':
                fetch('https://zenodo.org/records/'+r['record']+'/files/'+r['file']+'?download=1',data/r['file'])
            stage(r)
    elif mode in ('fetch-external','fetch-reference'):
        for r in config('inputs'):
            if r['file'].startswith('GSE163882' if mode=='fetch-external' else 'GSE176078'):
                fetch(r['url'],data/r['file'])
                verified(r['file'])
    else:raise ValueError(mode)
    print('PASS',mode)
