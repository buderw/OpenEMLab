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


def solve(spec, out=None):
    nodes, blocks, models = [], [], {}
    for block in spec["blocks"]:
        name = block["name"]
        if not re.fullmatch(r"[A-Za-z][A-Za-z0-9_]*", name) or name in models:
            raise ValueError("Choose unique alphanumeric block names")
        k, digest = extract(block)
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
    if out:
        (out/"assembly.cir").write_text("\n".join(spice)+"\n", encoding="ascii")
        report.render(out/"report.html", "Board assembly DC", result, [
            dict(name="Load voltage versus fraction of served demand", x=[0,1], xunit="", yunit="V",
                 lines={x["name"]:[supply,x["voltage_V"]] for x in result["loads"]})])
    return result
