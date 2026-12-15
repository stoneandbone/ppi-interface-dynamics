"""Rebuild the cpx_resnums column of data/interfaces.csv from the PDBePISA files in data/pisa/.

    python scripts/interfaces.py           # report rows that differ from interfaces.csv
    python scripts/interfaces.py --write   # write the rebuilt column

An interfacial residue is a residue with buried surface area > 0 in the PDBePISA interface
<PDB>_residue<interface>.xml (interface number = the pdbepisa column).
"""
import re
import sys
import xml.etree.ElementTree as ET
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[1]


def buried(xml):
    """{chain: [resnum, ...]} of residues with buried surface area > 0."""
    out = {}
    for r in ET.parse(xml).getroot().iter('RESIDUE'):
        if float(r.findtext('BURIEDSURFACEAREA')) > 0:
            chain, num = re.match(r'\s*([A-Za-z0-9]):[A-Za-z]+\s+(\d+)', r.findtext('STRUCTURE')).groups()
            out.setdefault(chain, set()).add(int(num))
    return {c: sorted(v) for c, v in out.items()}


df = pd.read_csv(ROOT / 'data' / 'interfaces.csv', dtype=str, keep_default_na=False)
for i, r in df.iterrows():
    new = ', '.join(map(str, buried(ROOT / 'data' / 'pisa' / f'{r.complex}_residue{r.pdbepisa}.xml').get(r.cpx_chain, [])))
    if new != r.cpx_resnums:
        print(f'{r.complex} chain {r.cpx_chain}: differs from interfaces.csv')
    df.loc[i, 'cpx_resnums'] = new
if '--write' in sys.argv:
    df.to_csv(ROOT / 'data' / 'interfaces.csv', index=False)
print(f'{len(df)} rows checked')
