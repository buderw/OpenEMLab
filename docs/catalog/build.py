"""Rebuild the reviewed comparison from versioned public feature records."""
import csv
from collections import Counter
import json
from assessment import ROOT,SOURCES,GROUPS,EVIDENCE


def raw_rows():
    raw={}
    for prefix,(vendor,filename) in SOURCES.items():
        for i,obj in enumerate(json.loads((ROOT/(filename+".json")).read_text(encoding="utf-8-sig")),1):
            assert obj["source"].startswith("https://") and obj["feature"] and obj["detail"]
            key=prefix+str(i)
            raw[key]=dict(obj,id=key,vendor=vendor)
    return raw


def build():
    raw=raw_rows()
    evidence={}
    for line in EVIDENCE.strip().splitlines():
        key,state,proof,note=line.split("|")
        assert key in raw and key not in evidence and state in ("Tested","Limited")
        path="tests/test_"+proof+".py"
        assert (ROOT.parent.parent/path).exists(),path
        evidence[key]=(state,path,note)
    used=set()
    rows=[]
    def add(ids,title):
        key=ids[0]
        refs=[raw[i] for i in ids]
        assert not used.intersection(ids)
        assert not set(ids[1:]).intersection(evidence)
        used.update(ids)
        status,test,scope=evidence.get(key,("Gap","",refs[0]["detail"]))
        category=refs[0]["category"]
        if key in ("H39","H42","H56","H71","H82","H83","A94"):category="SI"
        if key in ("H75","H76","H97","H101"):category="EM"
        if key in ("C2","C24","H125"):category="PI"
        if key in ("C26","H32","H34","H37"):category="Geometry"
        if key in ("H110","C116","A192"):category="Automation"
        rows.append(dict(id=key,feature=title,category=category,status=status,evidence=test,scope=scope,
                         vendors=sorted({r["vendor"] for r in refs}),sources=refs))
    for line in GROUPS.strip().splitlines():
        ids,label=line.split("|")
        add(ids.split(),label)
    for key,obj in raw.items():
        if key not in used:
            add([key],obj["feature"])
    assert used==set(raw)
    duplicates=[k for k,n in Counter(r["feature"].lower() for r in rows).items() if n>1]
    assert not duplicates,duplicates
    return sorted(rows,key=lambda x:(x["category"],x["feature"]))


def table(rows,axis):
    groups=sorted(set(v for x in rows for v in (x[axis] if axis=="vendors" else [x[axis]])))
    out=["| Group | Tested | Limited | Gap | Total |","|---|---:|---:|---:|---:|"]
    for group in groups:
        subset=[x for x in rows if group in x["vendors"]] if axis=="vendors" else [x for x in rows if x[axis]==group]
        c=Counter(x["status"] for x in subset)
        out.append(f'| {group} | {c["Tested"]} | {c["Limited"]} | {c["Gap"]} | {len(subset)} |')
    return "\n".join(out)


def generate():
    rows=build()
    raw=raw_rows()
    stats=Counter(x["status"] for x in rows)
    print(len(raw),len(rows),stats)
    print(table(rows,"category"))
    print(table(rows,"vendors"))
    with (ROOT/"coverage.csv").open("w",newline="",encoding="utf-8-sig") as out:
        w=csv.writer(out,lineterminator="\n")
        w.writerow(["ID","Capability","Area","Status","Vendors","OpenEMLab scope / next work","Related tests","Source IDs","Original labels","Source details","Official sources"])
        for r in rows:
            refs=r["sources"]
            w.writerow([r["id"],r["feature"],r["category"],r["status"],", ".join(r["vendors"]),
                        r["scope"],r["evidence"],*[" | ".join(x[k] for x in refs) for k in ("id","feature","detail","source")]])
    template=(ROOT/"template.html").read_text(encoding="utf8")
    data=json.dumps(rows,ensure_ascii=False,separators=(",",":")).replace("<","\\u003c")
    (ROOT/"coverage.html").write_text(template.replace("__RECORDS__",data),encoding="utf8",newline="\n")
    n=len(rows)
    target=(9*n+9)//10
    summary=f"""# OpenEMLab 0.9.0 feature coverage

[Interactive explorer](coverage.html) · [Filterable CSV](coverage.csv) · [Broader product and library index](portfolio.md) · [Build priorities](../ROADMAP.md)

**{stats['Tested']} tested ({stats['Tested']/n:.1%}), {stats['Limited']} limited ({stats['Limited']/n:.1%}), {stats['Gap']} gaps ({stats['Gap']/n:.1%})** across {n} distinct engineering tasks. {stats['Tested']+stats['Limited']} have at least some implementation. Limited rows earn no fractional credit. Counts measure breadth only, without weighting engineering effort or accuracy.

The 90% threshold is {target} tasks. Current breadth is {(stats['Tested']+stats['Limited'])/len(rows):.1%}. Reaching the threshold in tested scope requires {max(0,target-stats['Tested'])} further tested tasks. See the individual evidence before relying on a specific operation.

## By engineering area

{table(rows,"category")}

## By product family

{table(rows,"vendors")}

Vendor rows overlap. Each counts distinct jobs mapped to that vendor, including jobs shared with others. Status is for OpenEMLab's normalized job. A source's specific extra requirements can exceed the normalized job. Vendor coverage does not imply interchangeable solvers.

## How to read the comparison

* **Tested** means the stated engineering operation runs for the supported inputs and has related regression evidence. These tests do not establish vendor parity, standard compliance, hardware correlation or performance at scale.
* **Limited** means there is a narrower implementation, an experimental model or a partial workflow. The scope column names the limitation and the next work.
* **Gap** means the workbench lacks an implemented workflow for that task. Read the corresponding source detail for the expected behavior. A dependency that could eventually implement it does not count as coverage.

The snapshot contains {len(raw)} source entries from {len(set(x['source'] for x in raw.values()))} distinct URLs, checked 2026-12-13. [Siemens HyperLynx](https://www.siemens.com/en-us/products/pcb/hyperlynx/), [Cadence Celsius](https://www.cadence.com/en_US/home/tools/system-analysis/thermal-solutions/celsius-studio.html), [Ansys Electronics](https://www.ansys.com/products/electronics), [PyAEDT](https://aedt.docs.pyansys.com/version/stable/API/index.html) and [PyEDB](https://edb.docs.pyansys.com/version/stable/configuration/index.html) are the center of the review. Source links and paraphrased details accompany every row. Includes related modules and selected release notes, legacy fact sheets and version-specific product help. Some vendor pages require sign-in or redirect.

The unit is a distinct user task, not a menu command, patent, protocol version or license entitlement. We combined equivalent functions across sources while retaining separate rows when the method, input or output changes the task. For example, checking passivity and enforcing it are different operations. The matrix covers publicly documented electronics and adjacent workflows reviewed for this project. It cannot certify every feature across all releases, customer-only manuals, API methods or unrelated Ansys products. An absent vendor tag means no source was mapped here and does not establish that the vendor lacks a feature.

Run `python docs/catalog/build.py` from the project root to regenerate both outputs. The five source JSON files are ordered registries. [assessment.py](assessment.py) records the merges, decisions and evidence links. A source record keeps its original position as its ID. Append records rather than reordering them. Review the mapping on each change.
"""
    (ROOT/"README.md").write_text(summary,encoding="utf8",newline="\n")


if __name__=="__main__":
    generate()
