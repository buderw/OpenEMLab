"""Static terminal reduction and inter-board rail analysis."""
import re
import numpy as np
from scipy.linalg import block_diag
from scipy.sparse.csgraph import connected_components
from scipy.sparse.linalg import splu
from . import board, dc, report


def extract(block):
    pins = block["pins"]
    if len(pins) < 2 or len(set(pins)) != len(pins):
        raise ValueError("Select distinct board pins")
    pcb, rho, _, vias, _, nodes, triangles, terminals, _ = board._sheet(block, set(pins))
    xy, idx, thick, area, grad = dc._elements(nodes, triangles)
    dofs, ids = dc._reduce_contacts(terminals, len(xy))
    a, _ = dc._assemble(idx, grad, area*thick, rho, dofs, ids, block.get("contact_ohm", {}), vias)
    keep = [ids[p] for p in pins]
    _, labels = connected_components(a, directed=False)
    inner = np.setdiff1d(np.flatnonzero(np.isin(labels, labels[keep])), keep)
    k = a[keep][:, keep].toarray()
    if len(inner):
        b = a[inner][:, keep].toarray()
        k -= b.T @ splu(a[inner][:, inner].tocsc()).solve(b)
    k = (k+k.T)/2
    np.fill_diagonal(k, 0)
    np.fill_diagonal(k, -k.sum(axis=1))
    return k, pcb.digest


def _cells(spec):
    """Expand a block current table into explicitly weighted supply/return pairs."""
    import csv
    loads = []
    if "cell_map" in spec:
        with open(spec["cell_map"]["file"],encoding="utf-8-sig",newline="") as stream:
            table = csv.DictReader(stream)
            if table.fieldnames != ["cell","current_A"]:
                raise ValueError("Expected cell,current_A header")
            seen = set()
            for row in table:
                key = row["cell"]
                mapping = spec["cell_map"]["pins"]
                if key not in mapping or key in seen:
                    raise ValueError("Unknown or duplicate current cell")
                seen.add(key)
                pairs = mapping[key]
                weights = [dc._positive(x.get("weight",1),"pin weight") for x in pairs]
                if not pairs:
                    raise ValueError("Assign at least one supply pin pair")
                amps = dc._positive(float(row["current_A"]),"cell current")
                for i,(pair,w) in enumerate(zip(pairs,weights)):
                    loads.append(dict(name=f"{key}.{i}",positive=pair["positive"],
                                      negative=pair["negative"],current_A=amps*w/sum(weights)))
            if set(mapping)!=seen:
                raise ValueError("Missing current for mapped cell")
    return spec.get("loads",[])+loads


def solve(spec, out=None):
    from tempfile import TemporaryDirectory
    from pathlib import Path
    from . import ipc
    with TemporaryDirectory() as tmp:
        blocks,imports = [],{}
        for i,block in enumerate(spec["blocks"]):
            source = block["board"]
            if isinstance(source,dict):
                if source.get("format")!="ipc" or set(block)&{"via_padstacks","thickness_mm_by_layer","z_mm_by_layer"}:
                    raise ValueError("Choose IPC with its original stack and padstacks")
                path = Path(tmp)/str(i)
                info = ipc.solve(source,path)
                imports[block["name"]] = dict(file=source["file"],warnings=info["warnings"],
                                               split_nets=info["split_nets"],unresolved=info["unresolved"])
                block = dict(block,board=str(path/"imported.kicad_pcb"))
            blocks.append(block)
        return _assembly(dict(spec,loads=_cells(spec),blocks=blocks),out,imports)


def _assembly(spec,out,imports):
    if "cooling" not in spec:
        return _network(spec,out,extra=dict(board_imports=imports))
    from .airflow import solve as cool
    cooling = spec["cooling"]
    blocks = spec["blocks"]
    if any(b.get("contact_ohm") for b in blocks):
        raise ValueError("Temperature scaling requires copper-only PCB blocks")
    fixed = [extract(b) for b in blocks]
    names = [b["name"] for b in blocks]
    if set(names)!=set(cooling["cells_by_block"]):
        raise ValueError("Assign one cooling cell to each board")
    temp = np.full(len(blocks),float(cooling["reference_C"]))
    reference = temp.copy()
    alpha = dc._positive(cooling["alpha_per_K"],"resistivity coefficient")
    history = []
    for x,y in cooling["cells_by_block"].values():
        nx,ny = cooling["airflow"]["cells"]
        if type(x)!=int or type(y)!=int or not (0<=x<nx and 0<=y<ny):
            raise ValueError("Invalid board cooling cell")
    for _ in range(60):
        factors = 1+alpha*(temp-reference)
        if np.any(factors<=0):
            raise ValueError("Nonpositive copper resistance")
        scaled = [(k/f,digest) for (k,digest),f in zip(fixed,factors)]
        state = _network(spec,None,scaled)
        stream = cooling["airflow"]
        heaters = list(stream["heaters"])
        for name in names:
            watts = state["models"][name]["loss_W"]
            if watts>0:
                heaters.append(dict(name="PCB "+name,cell=cooling["cells_by_block"][name],W=watts))
        air = cool(dict(stream,heaters=heaters))
        target = np.array([air["plate_C"][y][x] for x,y in (cooling["cells_by_block"][k] for k in names)])
        history.append(dict(temperature_C=temp.tolist(),loss_W=state["assembly_loss_W"],
                            error_C=float(abs(target-temp).max())))
        if history[-1]["error_C"]<1e-5:
            break
        temp = .5*(temp+target)
    else:
        raise ValueError("Board temperature feedback did not converge")
    return _network(spec,out,scaled,dict(board_imports=imports,cooling=air,iteration_history=history,
                    block_temperature_C=dict(zip(names,temp.tolist())),
                    warnings=["One temperature per board. Only copper loss and explicit heaters enter cooling."]+air["warnings"]))


def _network(spec,out,extracted=None,extra=None):
    nodes, blocks, models = [], [], {}
    for index,block in enumerate(spec["blocks"]):
        name = block["name"]
        if not re.fullmatch(r"[A-Za-z][A-Za-z0-9_]*", name) or name in models:
            raise ValueError("Choose unique alphanumeric block names")
        k, digest = extract(block) if extracted is None else extracted[index]
        blocks.append(k)
        models[name] = dict(pins=block["pins"], conductance_S=k.tolist(), sha256=digest)
        nodes.extend(name+"."+p for p in block["pins"])
    src = spec["source"]
    if not nodes or src["negative"] not in nodes or not spec["loads"]:
        raise ValueError("Provide board blocks, a source return and loads")
    mask = np.arange(len(nodes)) != nodes.index(src["negative"])
    g = block_diag(*blocks)

    def port(item):
        p, n = item["positive"], item["negative"]
        if p == n or p not in nodes or n not in nodes:
            raise ValueError("Expected two distinct block pins")
        v = np.zeros(len(nodes))
        v[nodes.index(p)], v[nodes.index(n)] = 1, -1
        return v

    for link in spec.get("links", []):
        v = port(link)
        g += np.outer(v, v)/dc._positive(link["r_ohm"], "link resistance")
    spice = ["* DC passive board assembly in terminal order", ".subckt assembly "+" ".join(
        f"p{i}" for i in range(len(nodes)))]
    for i, j in zip(*np.triu_indices(len(nodes), 1)):
        if g[i,j] > 1e-9:
            raise ValueError("Mesh reduction requires negative resistance, refine mesh")
        if g[i,j] < 0:
            spice.append(f"R{i}_{j} p{i} p{j} {-1/g[i,j]:.16g}")
    spice.append(".ends assembly")
    source = port(src)
    supply = dc._positive(src["voltage_V"], "source voltage")
    r = dc._positive(src["r_ohm"], "source resistance")
    # Each passive connected component must belong to exactly one rail.
    from scipy.sparse import csr_matrix
    count, labels = connected_components(csr_matrix(g), directed=False)
    if count != 2 or len(set(labels[source != 0])) != 2:
        raise ValueError("Floating terminal or shorted rails")
    # Independent two-terminal measurements with the source and all loads removed.
    resistance = [[None]*len(nodes) for _ in nodes]
    for rail in range(count):
        idx = np.flatnonzero(labels == rail)
        inv = np.linalg.pinv(g[np.ix_(idx,idx)], hermitian=True)
        for i, u in enumerate(idx):
            for j, v in enumerate(idx):
                resistance[u][v] = float(inv[i,i]+inv[j,j]-2*inv[i,j])
    loads = spec["loads"]
    if len({x["name"] for x in loads}) != len(loads):
        raise ValueError("Duplicate load name")
    ports = np.stack([port(x) for x in loads])
    if np.any(ports @ (labels == labels[source.argmax()]) != 1):
        raise ValueError("Load polarity must agree with source")
    currents = np.array([dc._positive(x["current_A"], "current") for x in loads])
    demand = float(currents.sum())
    scale = min(1., dc._positive(src.get("limit_A", demand), "limit")/demand)
    currents *= scale
    z = np.linalg.inv((g+np.outer(source, source)/r)[mask][:, mask])
    transfer = ports[:,mask] @ z @ ports[:,mask].T
    volts = np.zeros(len(nodes))
    volts[mask] = z @ (source*supply/r-ports.T@currents)[mask]
    delivered = ports @ volts
    total = float(currents.sum())
    if min(delivered) <= 0:
        raise ValueError("Demand causes voltage collapse")
    result = dict(headline=f"{min(delivered):.5f} V minimum", demand_A=demand,
                  delivered_A=total, demand_fraction=scale, limited=scale < 1,
                  terminal_order=nodes, resistance_ohm=resistance, models=models, voltage_V=volts.tolist(),
                  transfer_ohm=transfer.tolist(), source_loss_W=r*total**2,
                  assembly_loss_W=float(volts@g@volts),
                  balance_error_W=float(total*(supply-r*total)-currents@delivered-volts@g@volts),
                  loads=[dict(name=x["name"], voltage_V=float(u), current_A=float(i),
                              drop_mV=float(1000*(supply-u))) for x,u,i in zip(loads,delivered,currents)],
                  link_currents_A=[float(port(x)@volts/x["r_ohm"]) for x in spec.get("links", [])])
    offset = 0
    for model,k in zip(models.values(),blocks):
        v = volts[offset:offset+len(k)]
        model["loss_W"] = float(v@k@v)
        model["terminal_A"] = (k@v).tolist()
        offset += len(k)
    if extra:
        result.update(extra)
    if out:
        (out/"assembly.cir").write_text("\n".join(spice)+"\n", encoding="ascii")
        charts = [
            dict(name="Load voltage versus fraction of served demand", x=[0,1], xunit="", yunit="V",
                 lines={x["name"]:[supply,x["voltage_V"]] for x in result["loads"]})]
        if extra and "iteration_history" in extra:
            history = extra["iteration_history"]
            charts.append(dict(name="Board temperature feedback",x=list(range(len(history))),
                               xunit="iteration",yunit="C",lines={
                               name:[r["temperature_C"][i] for r in history] for i,name in enumerate(models)}))
        report.render(out/"report.html", "Board assembly DC", result, charts)
    return result
