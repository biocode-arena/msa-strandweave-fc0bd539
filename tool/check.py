#!/usr/bin/env python3
"""Optional development check. Requires the separately supplied mini set/scorer."""
import argparse
import json
import os
from pathlib import Path
import runpy
import subprocess
import time

p = argparse.ArgumentParser()
p.add_argument('output', type=Path)
p.add_argument('--tool', type=Path, default=Path('align'))
p.add_argument('--dev', type=Path, default=Path('../dev/mini'))
p.add_argument('--scorer', type=Path, default=Path('../score.py'))
p.add_argument('--threads', type=int, default=8)
p.add_argument('--repeats', type=int, default=1)
a = p.parse_args()
scorer = runpy.run_path(str(a.scorer))
a.output.mkdir(parents=True, exist_ok=True)
runs = []
for repeat in range(a.repeats):
    families = {}
    for fam in sorted(a.dev.iterdir()):
        if not fam.is_dir():
            continue
        out = a.output / fam.name
        out.mkdir(exist_ok=True)
        start = time.monotonic()
        proc = subprocess.Popen([str((a.tool/'run.sh').resolve()), str(fam/'in.fasta'),
                                 str(out/'out.afa'), str(a.threads)])
        _, status, usage = os.wait4(proc.pid, 0)
        proc.returncode = os.waitstatus_to_exitcode(status)
        elapsed = time.monotonic() - start
        if proc.returncode:
            raise RuntimeError(f'{fam.name} exited with {proc.returncode}')
        rows = {k: v.upper() for k, v in scorer['_read_afa'](out/'out.afa')}
        cp, rp, cc, rc = scorer['_family_q_tc'](
            rows, scorer['_read_afa'](fam/'ref.fasta'), fam.name)
        families[fam.name] = {'tc': cc/rc, 'sp': cp/rp,
                             'wall_s': elapsed, 'peak_mib': usage.ru_maxrss/1024}
        print(repeat+1, fam.name, json.dumps(families[fam.name]), flush=True)
    result = scorer['score_run'](a.dev, a.output, a.dev, None)
    result['wall_s'] = sum(x['wall_s'] for x in families.values())
    result['peak_mib'] = max(x['peak_mib'] for x in families.values())
    result['families'] = families
    runs.append(result)
    print(json.dumps({k:v for k,v in result.items() if k!='families'}), flush=True)
(a.output/'results.json').write_text(json.dumps(runs, indent=2)+'\n')
