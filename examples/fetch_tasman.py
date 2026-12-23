"""Fetch the author's five public MAT files. Verify each before installation."""
from pathlib import Path
import hashlib
import json
import tempfile
import urllib.request

target=Path(__file__).resolve().parents[1]/'data'/'tasman_sea'
manifest=json.loads((target/'input_manifest.json').read_text())
def digest(path):
    with path.open('rb') as file:
        h=hashlib.sha256()
        for chunk in iter(lambda:file.read(1024*1024),b''):
            h.update(chunk)
        return h.hexdigest()

for name,entry in manifest.items():
    path=target/name
    if path.exists():
        if digest(path)!=entry['sha256']:
            raise ValueError(f'Existing {name} has a different checksum. Preserving the local copy.')
    else:
        revision=('c9933bb47cc76ba0890ec4e66defc73635e88597' if name=='ocean_idx.mat'
                  else 'cc36f494930b023dcdeed8f0476cd9e599877cc4')
        url=f'https://raw.githubusercontent.com/ZijieZhaoMMHW/MHW_tracking/{revision}/data/{name}'
        with tempfile.TemporaryDirectory(dir=target) as temp:
            downloaded=Path(temp)/name
            urllib.request.urlretrieve(url,downloaded)
            if digest(downloaded)!=entry['sha256']:
                raise ValueError(f'Unexpected checksum for {name}')
            with downloaded.open('rb') as src, path.open('xb') as dst:
                import shutil
                shutil.copyfileobj(src,dst)
    print('Verified',name)
