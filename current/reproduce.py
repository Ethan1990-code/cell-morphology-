"""Regenerate the revised comparisons using only saved estimates and predictions."""
import argparse
from pathlib import Path
import hashlib
import json
import shutil
import subprocess
import sys
import zipfile

def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('archive', type=Path, help='Local fixed-prediction ZIP, not distributed with the article or repository')
    parser.add_argument('--out', type=Path, default=Path('outputs/revised'))
    args = parser.parse_args()
    archive = args.archive.resolve()
    if not archive.is_file():
        parser.error("Local prediction archive not found. See README.md for data requirements.")
    work = args.out.resolve()
    work.mkdir(parents=True, exist_ok=False)
    with zipfile.ZipFile(archive) as bundle:
        hashes = json.loads(bundle.read('SHA256.json'))
        for name in bundle.namelist():
            if name == 'SHA256.json':
                continue
            payload = bundle.read(name)
            if hashlib.sha256(payload).hexdigest() != hashes[name]:
                raise ValueError('Checksum mismatch: ' + name)
            if name.startswith('current/') and name.endswith(('.csv', '.csv.gz')):
                dest = work / Path(name).name
                with dest.open('xb') as handle:
                    handle.write(payload)
    for script, params in [('replay.py', [str(archive)]), ('check_results.py', []), ('draw_main.py', ['plots'])]:
        shutil.copy2(Path(__file__).with_name(script), work / script)
        subprocess.run([sys.executable, script, *params], cwd=work, check=True)
    print('Revised plots and checks:', work)

if __name__ == '__main__':
    main()
