"""Reproducible numeric comparisons of saved summaries, with offline exports."""
from contextlib import closing
import csv
import hashlib
import json
from pathlib import Path
import re
import sqlite3
from xml.sax.saxutils import escape
from zipfile import ZipFile, ZIP_DEFLATED
from . import experiment,report


def _word(path,title,sections):
    """Write a portable, macro-free OOXML document containing native editable tables."""
    def paragraph(text,size=21,color="1B3549",bold=False):
        value=escape(str(text))
        weight="<w:b/>" if bold else ""
        return (f'<w:p><w:pPr><w:spacing w:after="100" w:before="70"/></w:pPr><w:r><w:rPr>{weight}'
                f'<w:color w:val="{color}"/><w:sz w:val="{size}"/></w:rPr><w:t>{value}</w:t></w:r></w:p>')

    body=[paragraph("OPENEMLAB   /   DESIGN REVIEW",21,"08746B",True),paragraph(title,38,bold=True)]
    for label,rows in sections:
        body.append(paragraph(label,28,"08746B",True))
        width=9300//len(rows[0])
        body.append('<w:tbl><w:tblPr><w:tblW w:w="9300" w:type="dxa"/></w:tblPr><w:tblGrid>'+
                    f'<w:gridCol w:w="{width}"/>'*len(rows[0])+'</w:tblGrid>')
        for i,row in enumerate(rows):
            fill="13374A" if not i else ("E6F4F3" if i%2 else "F2F6FA")
            body.append("<w:tr>"+("<w:trPr><w:tblHeader/></w:trPr>" if not i else ""))
            for text in row:
                body.append(f'<w:tc><w:tcPr><w:tcW w:w="{width}" w:type="dxa"/><w:shd w:fill="{fill}"/></w:tcPr>'+
                            paragraph(text,19,"FFFFFF" if not i else "1B3549",not i)+"</w:tc>")
            body.append("</w:tr>")
        body.append("</w:tbl>")
    body.append(paragraph("Deltas use the first run as the reference. Limits are project settings. Check solver warnings before release."))
    xml=('<w:document xmlns:w="http://schemas.openxmlformats.org/wordprocessingml/2006/main"><w:body>'+
         "".join(body)+'<w:sectPr><w:pgSz w:w="12240" w:h="15840"/><w:pgMar w:top="1200" w:bottom="1200" '
         'w:left="1440" w:right="1440" w:header="720" w:footer="720" w:gutter="0"/></w:sectPr></w:body></w:document>')
    with ZipFile(path,"w",ZIP_DEFLATED) as z:
        z.writestr("[Content_Types].xml",'<Types xmlns="http://schemas.openxmlformats.org/package/2006/content-types">'
                   '<Default Extension="rels" ContentType="application/vnd.openxmlformats-package.relationships+xml"/>'
                   '<Override PartName="/word/document.xml" ContentType="application/vnd.openxmlformats-officedocument.wordprocessingml.document.main+xml"/></Types>')
        z.writestr("_rels/.rels",'<Relationships xmlns="http://schemas.openxmlformats.org/package/2006/relationships">'
                   '<Relationship Id="rId1" Type="http://schemas.openxmlformats.org/officeDocument/2006/relationships/officeDocument" Target="word/document.xml"/></Relationships>')
        z.writestr("word/document.xml",xml)


def _text(value):
    if not isinstance(value,str) or not value.strip() or re.search(r"[\x00-\x08\x0b-\x1f]",value):
        raise ValueError("Use nonempty printable labels")
    return value


def solve(spec,out=None):
    title=_text(spec["title"])
    cases=spec["runs"]
    metrics=spec["metrics"]
    tables=spec.get("tables",["measurements","changes","warnings"])
    if (not tables or not set(tables)<= {"measurements","changes","warnings"} or
            len(set(tables))!=len(tables) or not 1<=len(metrics)<=50 or not 2<=len(cases)<=128):
        raise ValueError("Choose valid tables, 2..128 runs and 1..50 metrics")
    baseline={}
    results={}
    notes=[]
    rows=[]
    for case in cases:
        name=_text(case["name"])
        if name in results or name.lstrip().startswith(("=","+","-","@")):
            raise ValueError("Use unique safe run names")
        raw=Path(case["file"]).read_bytes()
        data=json.loads(raw)
        values={}
        for path,rule in metrics.items():
            if not re.fullmatch(r"[A-Za-z_][A-Za-z0-9_.]*",path) or set(rule)-{"min","max","max_change","label","unit"}:
                raise ValueError("Check paths and comparison rules")
            value=experiment.access(data,path)
            delta=value-baseline.setdefault(path,value)
            low=experiment.quantity(rule["min"],path) if "min" in rule else -float("inf")
            high=experiment.quantity(rule["max"],path) if "max" in rule else float("inf")
            limit=experiment.quantity(rule["max_change"],path) if "max_change" in rule else float("inf")
            if high<low or limit<0:
                raise ValueError("Invalid rule range")
            passed=low<=value<=high and abs(delta)<=limit
            values[path]=dict(value=value,delta=delta,passed=passed)
            rows.append([name,path,value,delta,passed])
        results[name]=dict(sha256=hashlib.sha256(raw).hexdigest(),metrics=values)
        for warning in data.get("warnings",[]):
            notes.append([name,_text(str(warning))])
    failed=sum(not row[-1] for row in rows)
    result=dict(headline=f"{failed} of {len(rows)} checks outside limits",failed=failed,
                reference=cases[0]["name"],results=results,rules=metrics,warnings=[f"{k} / {w}" for k,w in notes])
    if out:
        sections={}
        charts=[]
        for k,rule in metrics.items():
            label=_text(rule.get("label",k))
            unit=_text(rule["unit"]) if "unit" in rule else ""
            series=[r["metrics"][k]["value"] for r in results.values()]
            lines={"Measured":series}
            for bound in ["min","max"]:
                if bound in rule:
                    lines[bound]=[experiment.quantity(rule[bound],k)]*len(cases)
            charts.append(dict(name=label,x=list(range(1,len(cases)+1)),xunit="run",yunit=unit,lines=lines))
        sections["measurements"]=("Run measurements",[["Run","Metric","Value","Check"]]+[
            [name,metrics[k].get("label",k),f'{value:.6g} {metrics[k].get("unit","")}',"Pass" if ok else "Fail"]
            for name,k,value,_,ok in rows])
        sections["changes"]=("Changes from "+result["reference"],[["Run","Metric","Delta","Allowed absolute change"]]+[
            [name,metrics[k].get("label",k),f"{delta:+.6g}",metrics[k].get("max_change","Unbounded")]
            for name,k,_,delta,_ in rows if name!=result["reference"]])
        sections["warnings"]=("Solver warnings",[["Run","Warning"]]+(notes or [["All","None reported"]]))
        _word(out/"review.docx",title,[sections[t] for t in tables])
        with (out/"review.csv").open("w",newline="",encoding="utf8") as stream:
            writer=csv.writer(stream)
            writer.writerow(["run","metric","value","delta","passed"])
            writer.writerows(rows)
        with closing(sqlite3.connect(":memory:")) as db:
            db.executescript("""
                CREATE TABLE runs(name TEXT PRIMARY KEY, sha256 TEXT);
                CREATE TABLE measurements(run TEXT, metric TEXT, value REAL, delta REAL, passed INTEGER,
                                          PRIMARY KEY(run,metric));
                CREATE TABLE warnings(run TEXT, message TEXT);
                CREATE VIEW violations AS SELECT * FROM measurements WHERE passed=0;
            """)
            db.executemany("INSERT INTO runs VALUES (?,?)",[(k,r["sha256"]) for k,r in results.items()])
            db.executemany("INSERT INTO measurements VALUES (?,?,?,?,?)",rows)
            db.executemany("INSERT INTO warnings VALUES (?,?)",notes)
            db.commit()
            (out/"review.sqlite").write_bytes(db.serialize())
        report.render(out/"report.html",title,result,charts)
    return result
