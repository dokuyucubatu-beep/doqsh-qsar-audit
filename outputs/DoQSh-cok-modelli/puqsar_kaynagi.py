"""Fetch only the unmodified ICP module from the pinned official Merck repository."""
import hashlib
from pathlib import Path
from urllib.request import urlopen
rev='6998b6d44a2908c0aa3c26de9d9e731d8e5d1ee2'
target=Path(__file__).resolve().parent/'vendor'
for name,expected in {'puqsar/__init__.py':'e69de29bb2d1d6434b8b29ae775ad8c2e48c5391',
                      'puqsar/calibrators/__init__.py':'e69de29bb2d1d6434b8b29ae775ad8c2e48c5391',
                      'puqsar/calibrators/ICP.py':'611a04eba24e89641e4290d6a737ccecf2a700ae'}.items():
    with urlopen(f'https://raw.githubusercontent.com/Merck/puqsar/{rev}/{name}',timeout=45) as r:
        data=r.read()
    assert hashlib.sha1(b'blob '+str(len(data)).encode()+bytes([0])+data).hexdigest()==expected
    p=target/name;p.parent.mkdir(parents=True,exist_ok=True);p.write_bytes(data)
