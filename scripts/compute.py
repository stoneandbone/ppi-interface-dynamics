"""Compute every per-residue data file in results/ from data/structures/ and data/interfaces.csv.

    python scripts/compute.py              # all 28 structures
    python scripts/compute.py 1M10 1AUQ    # selected PDB IDs
    python scripts/compute.py --workers 8  # residues are scanned in parallel (default: all CPUs)

Writes results/<PDB>_<complex|unbound>_<quantity>.npy, one value per CA (residue index order), and
results/pdb/ with the values in the B-factor column (for the structure figures).
"""
import argparse
import os
from concurrent.futures import ProcessPoolExecutor
from multiprocessing import get_context
from pathlib import Path

import numpy as np
import pandas as pd
from prody import GNM, calcSqFlucts, confProDy, extendAtomicData, parsePDB, writePDB
from scipy.stats import zscore
from threadpoolctl import threadpool_limits

import scan
from hinges import global_hinges

confProDy(verbosity='none')
ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / 'results'


def interface_indices(ca, rows, unbound):
    """CA indices of the (pre-)interfacial residues listed in interfaces.csv (PDBePISA, BSA > 0)."""
    def lookup(chain):
        sel = ca if chain is None else ca.select(f'chain {chain}')
        return {} if sel is None else dict(zip(sel.getResnums().tolist(), sel.getResindices().tolist()))

    multi = len(set(ca.getChids()) - {''}) > 1   # unbound files with two copies need the chain (1V8Z, 2YVF)
    idx = []
    for _, r in rows.iterrows():
        if unbound and multi and pd.isna(r.unb_chain):
            continue
        lut = lookup(r.cpx_chain if not unbound else (r.unb_chain if multi else None))
        idx += [lut[int(n)] for n in str(r.cpx_resnums).split(',') if int(n) in lut]
    return np.array(sorted(set(idx)), dtype=int)


def hinge_residues(pdb, gnm, ca):
    """Global hinges of GNM modes 1-3 (Zhang, Gur & Bahar, PNAS 2024), with the per-complex settings used."""
    vecs = gnm.getEigvecs()[:, :3]
    if pdb == '3O17':   # residues where |eigenvector| <= 0.005
        hs = [np.flatnonzero(np.abs(vecs[:, m]) <= 0.005) for m in range(3)]
    elif pdb == '1JTG':   # computed with the earlier ProDy build on the cluster (see hinges.py)
        hs = global_hinges(vecs, legacy=True)
    elif pdb == '2HLE':
        hs = global_hinges(vecs, [c.numAtoms() for c in ca.getHierView().iterChains()], space=5, trim=10)
    else:
        hs = global_hinges(vecs)
    return np.array(sorted({h for m in hs for h in m}), dtype=int)


def _init(*args):
    global REF, CA, EXTRA
    REF, CA, EXTRA = args


def _perturb(i):
    with threadpool_limits(1):
        return scan.perturb(REF, CA, i, EXTRA[i])


def run(pdb, state, rows, workers):
    stem = f'{pdb}_{state}'
    ag = parsePDB(str(ROOT / 'data' / 'structures' / f'{stem}.pdb'))
    heavy, ca = ag.select('protein and heavy'), ag.select('calpha')
    assert (ca.getResindices() == np.arange(len(ca))).all(), 'residue indices must equal CA indices'
    xyz, ri, isca = ca.getCoords(), heavy.getResindices(), np.isin(heavy.getIndices(), ca.getIndices())
    extra = [heavy.getCoords()[(ri == r) & ~isca] for r in range(len(ca))]

    ref = scan.reference(xyz)
    with ProcessPoolExecutor(workers, get_context('spawn'), initializer=_init, initargs=(ref, xyz, extra)) as ex:
        shift, so, rel = np.array(list(ex.map(_perturb, range(len(ca)), chunksize=8))).T

    out = {
        'interface_residues': interface_indices(ca, rows, state == 'unbound'),
        'essentiality': scan.finish(shift),
        'spectral_overlap': so,
        'relative_stiffness': rel,
        'mean_stiffness': np.nansum(ref[3], axis=1) / len(ca),     # row mean of calcMechStiff, diagonal 0
    }
    gnm = {}
    for n in (3, 10):                                               # 3 modes: fluctuations; 10: hinges
        gnm[n] = GNM(stem)
        gnm[n].buildKirchhoff(ca)
        gnm[n].calcModes(n_modes=n)
    out['square_fluctuations'] = calcSqFlucts(gnm[3])
    if state == 'complex':
        out['hinge_residues'] = hinge_residues(pdb, gnm[10], ca)
    for k, v in out.items():
        np.save(OUT / f'{stem}_{k}.npy', v)

    (OUT / 'pdb').mkdir(exist_ok=True)
    writePDB(str(OUT / 'pdb' / f'{stem}_essentiality.pdb'), heavy, beta=extendAtomicData(out['essentiality'], ca, heavy)[0])
    writePDB(str(OUT / 'pdb' / f'{stem}_square_fluctuations.pdb'), heavy,
             beta=extendAtomicData(zscore(out['square_fluctuations']), ca, heavy)[0])
    print(stem, len(ca), 'residues', len(out['interface_residues']), 'interfacial', flush=True)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('pdb', nargs='*', help='PDB IDs (default: all in data/systems.csv)')
    ap.add_argument('--workers', type=int, default=os.cpu_count())
    a = ap.parse_args()
    systems = pd.read_csv(ROOT / 'data' / 'systems.csv').drop_duplicates('pdb')
    interfaces = pd.read_csv(ROOT / 'data' / 'interfaces.csv')
    OUT.mkdir(exist_ok=True)
    for _, s in systems.iterrows():
        if a.pdb and s.pdb not in a.pdb:
            continue
        rows = interfaces[interfaces.complex == s.complex]
        if s.state == 'unbound':
            rows = rows[rows.type == s.role]   # 'extra' unbound structures have no interface rows
        run(s.pdb, s.state, rows, a.workers)


if __name__ == '__main__':
    main()
