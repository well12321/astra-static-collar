"""Restore the finite polynomials and reports. Standard library only.
The archives and SHA256SUMS.txt must be next to this script. Existing
identical files are accepted. Differing files and unexpected paths stop it.
"""
from pathlib import Path
from hashlib import sha256
from zipfile import ZipFile

base=Path(__file__).resolve().parent
def run():
    hashes={}
    for line in (base/'SHA256SUMS.txt').read_text(encoding='utf8').splitlines():
        h,name=line.split('  ',1)
        if not (base/name).resolve().is_relative_to(base) or name in hashes:
            raise ValueError('Bad manifest entry.')
        hashes[name]=h
    restored=set()
    for file in ['predictors-1.zip','predictors-2.zip','predictors-3.zip','predictors-4.zip','intervals.zip']:
        with ZipFile(base/file) as archive:
            for item in archive.infolist():
                name=item.filename
                if name not in hashes or name in restored or not name.startswith(('predictors/','results/')):
                    raise ValueError('Unexpected entry: '+name)
                if item.file_size>16000000:
                    raise ValueError('Unexpected file size: '+name)
                p=base/name
                if not p.resolve().is_relative_to(base):
                    raise ValueError('Bad output path: '+name)
                data=archive.read(item)
                if sha256(data).hexdigest()!=hashes[name]:
                    raise ValueError('Digest failure: '+name)
                if p.exists():
                    if p.read_bytes()!=data:
                        raise FileExistsError('Different file exists: '+name)
                else:
                    p.parent.mkdir(exist_ok=True,parents=True)
                    with p.open('xb') as stream:stream.write(data)
                restored.add(name)
        print('checked',file)
    if any(name.startswith(('predictors/','results/')) and name not in restored for name in hashes):
        raise ValueError("Missing input data.")
    print('Verified',len(restored),'input and reference files.')
    print('Run python -B replay.py integrity to check the code as well.')
if __name__=='__main__':run()

