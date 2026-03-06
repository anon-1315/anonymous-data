import sys,os
import subprocess
from pathlib import Path
from glob import glob

def run_cmd(args, timeout=None, capture=True):
    res = subprocess.run(
        args,
        check=False,
        capture_output=capture,
        text=True
    )
    return res.returncode, (res.stdout or ""), (res.stderr or "")


def main():
    rep= sys.argv[1]
    ref_net     = sys.argv[2]
    num_taxa    = int(sys.argv[3])
    distance_mat= Path(sys.argv[4])
    out_file    = Path(sys.argv[5])

    scripts = Path("/mnt/home/alaminmd/research/scripts")

    # remove previous out_file (safely)
    if out_file.exists():
        out_file.unlink()

    ref_net_without_bl=Path(f"{ref_net}_without_bl.net")
    # 1) drop branch lengths from the reference network
    cmd_drop = ["python3", str(scripts / "drop_taxon_network.py"),
                str(ref_net), str(num_taxa+2), ref_net_without_bl]    ##the way the code is written, any drop taxon command will drop the bl. So just putting a random non-leaf label (here num_taxa+2)
    rc, out, err = run_cmd(cmd_drop)
    if rc != 0:
        print(f"drop_taxon_network.py for ref failed")
        return
    if not ref_net_without_bl.exists():
        print(f"expected file {ref_net_without_bl} not found after drop;")
        return
    cmd = f"python3 {scripts / 'fix_unary_root_extnewick.py'} {ref_net_without_bl} {ref_net_without_bl}"

    os.system(cmd)
 
    for i in range(1, num_taxa + 1):
        print(f"iteration {i}/{num_taxa}")

        without_net = Path(f"without_{i}_"+ref_net)
        placed_tree = Path(f"{i}_p_"+ref_net)

        # 1) drop taxon
        cmd_drop = ["python3", str(scripts / "drop_taxon_network.py"),
                    str(ref_net), str(i), without_net]
        rc, out, err = run_cmd(cmd_drop)
        if rc != 0:
            print(f"drop_taxon_network.py failed")
            continue
        if not without_net.exists():
            print(f"expected file {without_net} not found after drop; skipping i={i}.")
            continue
        
        cmd_place = ["python3", str(scripts / "query-placement.py"),
                     "--dist-tsv", str(distance_mat),
                     "--newick", str(without_net),
                     "--query", str(i)]
        rc, out, err = run_cmd(cmd_place)
        if rc != 0 or not out.strip():
            print(f"query-placement.py failed")
            continue
        placed_tree.write_text(out)


        cmd = f"python3 {scripts / 'fix_unary_root_extnewick.py'} {without_net} {without_net}"
        os.system(cmd)

        cmd = f"python3 {scripts / 'fix_unary_root_extnewick.py'} {placed_tree} {placed_tree}"
        os.system(cmd)
        cmd_cmp = ["python3", str(scripts / "compareNets.py"),
                   str(ref_net_without_bl), str(placed_tree), str(rep), str(i), "0"]
        rc, out, err = run_cmd(cmd_cmp)
        if rc != 0:
            print(f"compareNets.py failed")
            continue
        with out_file.open("a") as fh:
            fh.write(out if out.endswith("\n") else out + "\n")
    for p in glob("*_nexus_output"):
        try:
            Path(p).unlink()
        except Exception as e:
            print(f"could not remove {p}: {e}")

    print(f"leave-one-out complete.")

if __name__ == "__main__":
    main()
