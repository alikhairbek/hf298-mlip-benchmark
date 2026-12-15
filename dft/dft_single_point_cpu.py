#!/usr/bin/env python3
"""wB97M-V/def2-TZVPD single points on CPU (PySCF) at the UMA-m geometries, for molecules that the GPU run did not reach.

Two-grid scheme that reproduces the GPU values (self-consistent VV10, (99,590) grid) to within 0.004 kcal/mol on 34 common systems:
SCF without the non-local term on a (50,194) grid, one evaluation of the energy of that density on the (99,590) grid, and the VV10 energy
evaluated once on a (50,194) SG-1 grid.  Density fitting with def2-universal-jkfit.

usage: python dft_single_point_cpu.py dft_inputs.json out.jsonl ID [ID ...]
"""
import sys, json, time
from pyscf import gto, dft, lib
lib.num_threads(2)
SET = dict(xc="wb97m-v", basis="def2-tzvpd", scf_grid=(50, 194), fine_grid=(99, 590), nlc_grid=(50, 194), conv_tol=1e-9)

def single_point(symbols, positions, spin=0):
    mol = gto.M(atom=[(s, tuple(p)) for s, p in zip(symbols, positions)], basis=SET["basis"], unit="Angstrom", charge=0, spin=spin, verbose=0, max_memory=5500)
    t0 = time.time()
    mf = (dft.RKS(mol) if spin == 0 else dft.UKS(mol)).density_fit(); mf.xc = SET["xc"]; mf.nlc = False
    mf.grids.atom_grid = SET["scf_grid"]; mf.conv_tol = SET["conv_tol"]; mf.max_cycle = 150
    e_c = mf.kernel()
    if not mf.converged:
        mf.level_shift = 0.3; mf.damp = 0.3; e_c = mf.kernel(dm0=mf.make_rdm1())
    dm = mf.make_rdm1(); t1 = time.time()
    mf.grids = dft.gen_grid.Grids(mol); mf.grids.atom_grid = SET["fine_grid"]; mf.grids.build()
    e_f = mf.energy_tot(dm=dm); t2 = time.time()
    g = dft.gen_grid.Grids(mol); g.atom_grid = SET["nlc_grid"]; g.prune = dft.gen_grid.sg1_prune; g.build()
    n, enlc, v = mf._numint.nr_nlc_vxc(mol, g, SET["xc"], dm if spin == 0 else dm[0] + dm[1]); t3 = time.time()
    return dict(e_tot_ha=float(e_f + enlc), e_scf_coarse_ha=float(e_c), e_fine_ha=float(e_f), e_nlc_ha=float(enlc), converged=bool(mf.converged), nao=int(mol.nao),
                scf="density fitting; CPU two-grid scheme, VV10 evaluated once", seconds=round(t3 - t0, 1), t_scf=round(t1 - t0, 1), t_fine=round(t2 - t1, 1), t_nlc=round(t3 - t2, 1))

if __name__ == "__main__":
    inp = json.load(open(sys.argv[1])); mols = {m["id"]: m for m in (inp["molecules"] if isinstance(inp, dict) else inp)}
    done = set()
    try: done = {json.loads(l)["id"] for l in open(sys.argv[2]) if l.strip()}
    except FileNotFoundError: pass
    for i in sys.argv[3:]:
        if i in done: continue
        m = mols[i]; r = single_point(m["symbols"], m["positions"]); r.update(id=i, name=m["name"], n_atoms=len(m["symbols"]))
        with open(sys.argv[2], "a") as f: f.write(json.dumps(r) + "\n")
        print(f"{i} {m['name'][:30]:30s} nat={r['n_atoms']:2d} nao={r['nao']:3d} E={r['e_tot_ha']:.6f} conv={r['converged']} {r['seconds']:.0f} s", flush=True)
