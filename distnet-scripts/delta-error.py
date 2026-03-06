#!/usr/bin/env python3
import sys,os
import subprocess
import re
from pathlib import Path
from glob import glob

SCRIPTS_DIR  = Path("/mnt/home/alaminmd/research/scripts")

_float_pat = re.compile(r"[-+]?(?:\d+\.?\d*|\.\d+)(?:[eE][-+]?\d+)?")

def run_cmd(argv, capture=True):
    res = subprocess.run(
        argv, check=False,
        capture_output=capture, text=True
    )
    return res.returncode, (res.stdout or ""), (res.stderr or "")


def first_float_or_none(text: str):
    m = _float_pat.search(text)
    if not m:
        return None
    try:
        return float(m.group(0))
    except Exception:
        return None

def main():
    num_taxa = int(sys.argv[1])
    rep      = sys.argv[2]
    true_net = sys.argv[3]
    ref_net=sys.argv[4]

    placement_errors = Path(f"placement_errors_{rep}_"+ref_net)
    backbone_errors  = Path(f"backbone_errors_{rep}_"+ref_net)
    delta_errors     = Path(f"delta_error_{rep}_"+ref_net)

    true_net_without_bl=Path(f"truenet_without_bl.net")

    for p in (placement_errors, backbone_errors, delta_errors):
        if p.exists():
            p.unlink()
    
    print(f"Replica {rep} running")
    
    # --- 1) DROP bl from the true network ---
    drop_cmd = ["python3", str(SCRIPTS_DIR / "drop_taxon_network.py"),
                str(true_net), str(num_taxa+3), true_net_without_bl]  ##the way the code is written, any drop taxon command will drop the bl. So just putting a random non-leaf label (here num_taxa+3)
    rc, out, err = run_cmd(drop_cmd)
    cmd = f"python3 {SCRIPTS_DIR / 'fix_unary_root_extnewick.py'} {true_net_without_bl} {true_net_without_bl}"

    os.system(cmd)

    for i in range(1, num_taxa + 1):
        print(f"iteration {i}/{num_taxa}")

        placement_t = Path(f"{i}_p_"+ref_net)
        ref_backbone_t  = Path(f"without_{i}_"+ref_net)  # pre-existing reference backbone
        new_without_t   = Path(f"without_{i}_"+true_net)      # newly generated in CWD

        drop_cmd = ["python3", str(SCRIPTS_DIR / "drop_taxon_network.py"),
                    str(true_net), str(i), new_without_t]
        rc, out, err = run_cmd(drop_cmd) 
        cmd = f"python3 {SCRIPTS_DIR / 'fix_unary_root_extnewick.py'} {new_without_t} {new_without_t}"

        os.system(cmd)
        placement_val = None
        if placement_t.exists():
            cmp_cmd_placement = [
                "python3", str(SCRIPTS_DIR / "compareNets.py"),
                str(true_net_without_bl), str(placement_t), str(rep), str(i), "0"
            ]
            rc, out, err = run_cmd(cmp_cmd_placement)
            with placement_errors.open("a") as fh:
                fh.write(out if out.endswith("\n") else out + "\n")
                placement_val = first_float_or_none(out)
        else:
            print(f"missing placement file\n")

        backbone_val = None
        cmp_cmd_backbone = [
            "python3", str(SCRIPTS_DIR / "compareNets.py"),
            str(new_without_t), str(ref_backbone_t), str(i), str(rep), "0"
        ]
        rc, out, err = run_cmd(cmp_cmd_backbone)
        with backbone_errors.open("a") as fh:
            fh.write(out if out.endswith("\n") else out + "\n")
            backbone_val = first_float_or_none(out)

        if (placement_val is not None) and (backbone_val is not None):
            delta = placement_val - backbone_val
            with delta_errors.open("a") as fh:
                fh.write(f"{delta:.10g}\n")

    for p in glob("*nexus*"):
        try:
            Path(p).unlink()
        except Exception as e:
            print(f"could not remove {p}: {e}")

if __name__ == "__main__":
    main()
