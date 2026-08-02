#!/usr/bin/env python3
"""Run the n=9 integrated certificate chain.

Profiles:
  quick       - deterministic low-degree and cached consistency checks.
  reconstruct - high-degree exact resultant reconstructions.
  heavy       - source-level Hessian provenance and long interval jobs.
  full        - quick + reconstruct + heavy.
"""
from __future__ import annotations
import argparse, os, subprocess, sys, time
from pathlib import Path
HERE=Path(__file__).resolve().parent
PYTHON=sys.executable
QUICK=[
 'n9_support_orbits_exact.py','n9_l3_exact.py','n9_l5_exact.py',
 'n9_multigap_333_exact.py','n9_multigap_234_exact.py',
 'n9_multigap_45_exact.py','n9_multigap_36_exact.py',
 'n9_l7_structure_fast.py','n9_l7_R_branch_exact.py',
 'n9_l7_R_sign_exact.py','n9_l7_e_saddle.py','n9_l7_e_window_complete.py',
 'round3/n9_nonpal_GS_reconstruction.py',
 'round3/n9_nonpal_bifurcation_exact.py',
 'round3/n9_lower_pitchfork_coeff_reg.py',
 'round3/n9_nonpal_core_unique_sigma.py',
 'round3/n9_tail_endpoint_cert.py',
 'round3/n9_endpoint_regularity_iv.py',
 'n9_s0_uniform_exact.py','n9_integration_logic.py',
]
RECONSTRUCT=[
 'n9_l7_exact_structure.py','n9_l9_pal_exact.py','n9_endpoint_order_exact.py',
 'round3/n9_tail_laurent_D.py','round3/n9_pitch_theta_tube_build.py',
]
HEAVY=[
 'round3/n9_qdir_theta_builder_exact.py',
 'round3/n9_q_mean_envelope_full_cert.py',
 'round3/n9_pitch_collar_concavity_cert.py',
 'round3/n9_a7_no_reentry_cert.py',
 'round3/n9_a7_no_reentry_seam_exact.py',
]

def run(rel):
    path=HERE/rel; env=os.environ.copy(); env['PYTHONUTF8']='1'; env['PYTHONUNBUFFERED']='1'
    print(f'\n===== {rel} =====',flush=True); t=time.time()
    cp=subprocess.run([PYTHON,str(path)],cwd=str(path.parent),env=env)
    dt=time.time()-t
    print(f'[exit {cp.returncode}] {rel} ({dt:.2f}s)',flush=True)
    if cp.returncode: raise SystemExit(cp.returncode)

def main():
    ap=argparse.ArgumentParser(); ap.add_argument('--profile',choices=['quick','reconstruct','heavy','full'],default='quick')
    a=ap.parse_args(); jobs=(QUICK if a.profile=='quick' else RECONSTRUCT if a.profile=='reconstruct' else HEAVY if a.profile=='heavy' else QUICK+RECONSTRUCT+HEAVY)
    for f in jobs: run(f)
    print(f'\nDONE-N9-INTEGRATION profile={a.profile} scripts={len(jobs)} failures=0')
if __name__=='__main__':main()
