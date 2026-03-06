import argparse
import csv
import re
import sys
from collections import defaultdict

def load_distance_tsv(path):
    with open(path, newline="") as f:
        rdr = csv.reader(f, delimiter="\t")
        rows = [r for r in rdr if any(cell.strip() for cell in r)]

    if len(rows) < 2:
        raise ValueError("TSV appears empty or lacks data rows.")

    header = [h.strip() for h in rows[0]]
    if header[0].lower() != "taxon":
        raise ValueError("First header cell must be 'taxon'.")

    taxa = header[1:]
    n = len(taxa)
    D = {t: {} for t in taxa}

    for r in rows[1:]:
        row_label = r[0].strip()
        vals = r[1:]
        if row_label not in D:
            continue
        if len(vals) != n:
            raise ValueError(f"Row for '{row_label}' has {len(vals)} values; expected {n}.")
        for col_label, val in zip(taxa, vals):
            d = float(val) if val != "" else (0.0 if row_label == col_label else float("nan"))
            D[row_label][col_label] = d
            D[col_label].setdefault(row_label, d)
    for a in taxa:
        for b in taxa:
            if a == b:
                D[a][b] = 0.0
            else:
                if b in D[a]:
                    D[b][a] = D[a][b]
                elif a in D[b]:
                    D[a][b] = D[b][a]
                else:
                    raise ValueError(f"Missing distance for ({a},{b}).")

    return D, taxa


def all_nodes(children, parents):
    return set(children.keys()) | set(parents.keys())

def roots(children, parents):
    nodes = all_nodes(children, parents)
    return [v for v in nodes if len(parents.get(v, set())) == 0]

def is_leaf(children, v):
    return len(children.get(v, [])) == 0

def all_leaves(children, parents):
    nodes = all_nodes(children, parents)
    return [v for v in nodes if is_leaf(children, v)]

def leaves_under(children, v):
    out = set()
    stack = [v]
    while stack:
        x = stack.pop()
        ch = children.get(x, [])
        if not ch:
            out.add(x)
        else:
            stack.extend(ch)
    return out

def remove_edge(children, parents, u, v):
    if v in children.get(u, []):
        children[u].remove(v)
    if u in parents.get(v, set()):
        parents[v].remove(u)

def add_edge(children, parents, u, v):
    if v not in children[u]:
        children[u].append(v)
    parents[v].add(u)
    _ = children[v]
    _ = parents[u]

def split_edge(children, parents, u, v, w):
    _ = children[w]; _ = parents[w]
    remove_edge(children, parents, u, v)
    add_edge(children, parents, u, w)
    add_edge(children, parents, w, v)
    return w

def child_towards_leaf(children, target_leaf, node):
    for c in children.get(node, []):
        if target_leaf in leaves_under(children, c):
            return c
    return None

def leaves_under_excluding_child(children, parent_node, exclude_child):
    out = set()
    for c in children.get(parent_node, []):
        if c == exclude_child:
            continue
        out |= leaves_under(children, c)
    return out



def internal_dmin_dmax(D, q, children, parent_node, path_child, include_q):
    S_path = set(leaves_under(children, path_child))
    if include_q:
        S_path.add(q)

    S_sib = set()
    for c in children.get(parent_node, []):
        if c != path_child:
            S_sib |= leaves_under(children, c)
    overlap = S_path & S_sib
    S_path -= overlap
    S_sib  -= overlap

    if not S_path or not S_sib:
        return float("inf"), float("-inf")

    dmin = float("inf")
    dmax = float("-inf")
    for x in S_path:
        row = D[x]
        for y in S_sib:
            d = row[y]
            if d < dmin:
                dmin = d
            if d > dmax:
                dmax = d
    return dmin, dmax


def dmin_between_sets(D, S, T, symmetric_overlap=True, keep_in_T=None):
    S = set(S); T = set(T)
    overlap = S & T

    if keep_in_T is None:
        keep_in_T = set()

    if symmetric_overlap:
        S -= overlap
        T -= overlap
    else:
        keep = overlap & keep_in_T
        rem = overlap - keep
        S -= keep
        S -= rem
        T -= rem

    if not S or not T:
        return float("inf"), (None, None)

    best = float("inf")
    arg = (None, None)
    for x in S:
        row = D[x]
        for y in T:
            d = row[y]
            if d < best:
                best = d
                arg = (x, y)
                if best == 0.0:
                    break
    return best, arg


def dmin_PP2_special(D, q, children, P, R, P2, include_q_in_P=True):
    SP = set(leaves_under_excluding_child(children, P, R))
    if include_q_in_P:
        SP.add(q)
    ST = set(leaves_under(children, P2))
    leaves_R = set(leaves_under(children, R))
    return dmin_between_sets(D, SP, ST, symmetric_overlap=False, keep_in_T=leaves_R)

def place_query(D, q, children, parents):
    # pick closest leaf a*
    leaves = all_leaves(children, parents)
    if not leaves:
        raise ValueError("Backbone has no leaves.")
    a_star = min(leaves, key=lambda a: (D[q][a], a))
    baseline = D[q][a_star]
    uid = 0
    def new_w():
        nonlocal uid
        uid += 1
        return f"w_{uid}"

    # if a* is a root
    if len(parents[a_star]) == 0:
        add_edge(children, parents, a_star, q)
        return

    child_on_path = a_star

    while True:
        # score all parents of child_on_path using EXCLUDE-q
        ps = list(parents[child_on_path])
        if not ps:
            add_edge(children, parents, child_on_path, q)
            return

        scored = []
        for u in ps:
            dm, dx = internal_dmin_dmax(D, q, children, u, child_on_path, include_q=False)
            scored.append((u, dm, dx))

        # choose best parent by (Dmin, Dmax, name)
        parent_node, parent_dmin, parent_dmax = min(scored, key=lambda t: (t[1], t[2], t[0]))

        # climb if improves vs baseline
        if parent_dmin < baseline:
            child_on_path = parent_node
            continue

    
        # Special case 1: chosen parent is reticulate (has >=2 parents)
    
        if len(parents[parent_node]) >= 2:
            R = parent_node
            gp_list = sorted(list(parents[R]))

            # choose u* by EXCLUDE-q on each grandparent gp -> R
            scored_ex = []
            for gp in gp_list:
                dm_ex, dx_ex = internal_dmin_dmax(D, q, children, gp, R, include_q=False)
                scored_ex.append((gp, dm_ex, dx_ex))
            u_star, ustar_dm_ex, ustar_dx_ex = min(scored_ex, key=lambda t: (t[1], t[2], t[0]))

            if ustar_dm_ex < baseline:
                child_on_path = u_star
                continue

            # typical case: exactly two upstream parents
            if len(gp_list) == 2:
                other = gp_list[0] if gp_list[1] == u_star else gp_list[1]

                dm_ex, dx_ex = internal_dmin_dmax(D, q, children, other, R, include_q=False)
                dm_in, dx_in = internal_dmin_dmax(D, q, children, other, R, include_q=True)

                if dm_in != dm_ex:
                    w = new_w()
                    split_edge(children, parents, R, child_on_path, w)
                    add_edge(children, parents, w, q)
                    return

                if dx_ex < dx_in:
                    w = new_w()
                    split_edge(children, parents, u_star, R, w)
                    add_edge(children, parents, w, q)
                    return

                w = new_w()
                split_edge(children, parents, R, child_on_path, w)
                add_edge(children, parents, w, q)
                return


            w = new_w()
            split_edge(children, parents, R, child_on_path, w)
            add_edge(children, parents, w, q)
            return

       
        # Reticulation on path: child_on_path has >=2 parents
  
        if len(parents[child_on_path]) >= 2:
            all_ps = sorted(list(parents[child_on_path]))
            # other parent (not the chosen one)
            other = min([u for u in all_ps if u != parent_node])

            dmin_excl, dmax_excl = internal_dmin_dmax(D, q, children, other, child_on_path, include_q=False)
            dmin_incl, dmax_incl = internal_dmin_dmax(D, q, children, other, child_on_path, include_q=True)

            if dmin_incl != dmin_excl:
            
                ch = children.get(child_on_path, [])
                if not ch:
                    add_edge(children, parents, child_on_path, q)
                else:
                    w = new_w()
                    split_edge(children, parents, child_on_path, ch[0], w)
                    add_edge(children, parents, w, q)
                return

            if dmax_excl < dmax_incl:
                w = new_w()
                split_edge(children, parents, parent_node, child_on_path, w)
                add_edge(children, parents, w, q)
                return

            ch = children.get(child_on_path, [])
            if not ch:
                add_edge(children, parents, child_on_path, q)
            else:
                w = new_w()
                split_edge(children, parents, child_on_path, ch[0], w)
                add_edge(children, parents, w, q)
            return

      
        # Special case 2: P has reticulate sibling R
       
        P = parent_node
        path_child = child_towards_leaf(children, a_star, P)
        if path_child is None:
            w = new_w()
            split_edge(children, parents, P, child_on_path, w)
            add_edge(children, parents, w, q)
            return

        R_candidates = [sib for sib in children.get(P, [])
                        if sib != path_child and len(parents[sib]) > 1]

        if R_candidates:
            R = min(R_candidates)
            P2_candidates = [pp for pp in parents[R] if pp != P]
            if not P2_candidates:
                w = new_w()
                split_edge(children, parents, P, path_child, w)
                add_edge(children, parents, w, q)
                return
            P2 = min(P2_candidates)

            dmin_PP2, _ = dmin_PP2_special(D, q, children, P, R, P2, include_q_in_P=True)

            leaves_R = leaves_under(children, R)
            dmin_qR, _ = dmin_between_sets(D, {q}, leaves_R)

            leaves_path = leaves_under(children, path_child)
            dmin_pathR, _ = dmin_between_sets(D, leaves_path, leaves_R)

            if (dmin_qR == dmin_PP2) and (dmin_qR < dmin_pathR):
                w = new_w()
                split_edge(children, parents, P, R, w)
                add_edge(children, parents, w, q)
                return

            if (dmin_pathR == dmin_PP2) and (dmin_pathR < dmin_qR):
                P_parents = sorted(list(parents[P]))
                if P_parents:
                    GP = min(P_parents)
                    w = new_w()
                    split_edge(children, parents, GP, P, w)
                    add_edge(children, parents, w, q)
                    return
                else:
                    w = new_w()
                    split_edge(children, parents, P, path_child, w)
                    add_edge(children, parents, w, q)
                    return

            w = new_w()
            split_edge(children, parents, P, path_child, w)
            add_edge(children, parents, w, q)
            return

        w = new_w()
        split_edge(children, parents, parent_node, child_on_path, w)
        add_edge(children, parents, w, q)
        return

def parse_enewick(newick_str):
    s = newick_str.strip()
    if not s.endswith(";"):
        raise ValueError("Newick must end with ';'")
    s = s[:-1].strip()

    i = 0
    internal_id = 0
    children = defaultdict(list)
    parents = defaultdict(set)
    hybrid_map = {}

    def new_internal():
        nonlocal internal_id
        internal_id += 1
        return f"I_{internal_id}"

    def peek():
        return s[i] if i < len(s) else ""

    def skip_ws():
        nonlocal i
        while i < len(s) and s[i].isspace():
            i += 1

    def read_name():
        nonlocal i
        skip_ws()
        start = i
        while i < len(s) and s[i] not in "(),:":
            i += 1
        return s[start:i].strip()

    def maybe_skip_length():
        nonlocal i
        skip_ws()
        if peek() == ":":
            i += 1
            while i < len(s) and s[i] not in ",)":
                i += 1
        skip_ws()

    def add_edge(u, v):
        if v not in children[u]:
            children[u].append(v)
        parents[v].add(u)
        _ = children[v]
        _ = parents[u]

    def parse_subtree():
        nonlocal i
        skip_ws()
        if peek() == "(":
            i += 1
            skip_ws()
            ch_list = [parse_subtree()]
            skip_ws()
            while peek() == ",":
                i += 1
                skip_ws()
                ch_list.append(parse_subtree())
                skip_ws()
            if peek() != ")":
                raise ValueError(f"Expected ')' at position {i}")
            i += 1
            skip_ws()

            name = read_name()
            if name == "":
                name = new_internal()

            if name.startswith("#"):
                name = hybrid_map.setdefault(name, name)

            maybe_skip_length()

            for c in ch_list:
                add_edge(name, c)

            return name
        else:
            name = read_name()
            if not name:
                raise ValueError(f"Empty leaf at position {i}")
            if name.startswith("#"):
                name = hybrid_map.setdefault(name, name)
            maybe_skip_length()
            return name

    root = parse_subtree()
    skip_ws()
    if i != len(s):
        raise ValueError(f"Trailing characters at {i}: '{s[i:]}'")

    return children, parents, root


def to_enewick_unlabeled_internals(children, parents, root):
    expanded_hybrid = set()

    def is_hybrid(node):
        return node.startswith("#") or len(parents[node]) > 1

    sys.setrecursionlimit(10000)

    def ser(node):
        ch = children.get(node, [])
        if not ch:
            return node

        if is_hybrid(node):
            if node in expanded_hybrid:
                return node
            expanded_hybrid.add(node)

        ch2 = ch
        inside = ",".join(ser(c) for c in ch2)
        if is_hybrid(node):
            return f"({inside}){node}"
        else:
            return f"({inside})"

    return ser(root) + ";"

def main():
    ap = argparse.ArgumentParser(description="query placement script")
    ap.add_argument("--newick", required=True)
    ap.add_argument("--dist-tsv", required=True)
    ap.add_argument("--query", required=True)
    args = ap.parse_args()

    with open(args.newick, "r") as f:
        newick_str = f.read().strip()

    children, parents, root = parse_enewick(newick_str)

    D, taxa = load_distance_tsv(args.dist_tsv)
    q = args.query
    if q not in D:
        raise ValueError(f"Query '{q}' not found in matrix labels: {taxa}")

    place_query(D, q, children, parents)

    nodes = all_nodes(children, parents)
    if root not in nodes:
        rs = roots(children, parents)
        if rs:
            root = rs[0]

    print(to_enewick_unlabeled_internals(children, parents, root))


if __name__ == "__main__":
    main()
