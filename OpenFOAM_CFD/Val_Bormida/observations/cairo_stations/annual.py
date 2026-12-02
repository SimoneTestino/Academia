"""Reconcile published station indicators. Requires pdftotext (Poppler)."""
import argparse
import csv
import io
import json
import re
import subprocess
from collections import Counter
from pathlib import Path
from zipfile import ZipFile

IDS = {"S150002": "Bivio Farina", "S150011": "Mazzucca", "S150012": "Bragno",
       "S150014": "Villa Sanguinetti", "S180001": "Carcare",
       "S230009": "Cengio–Rio Parasacco", "S260001": "Cosseria"}
CHECK = {"report": "https://www.provincia.savona.it/sites/default/files/allegati/ippc/documenti-autocontrolli/report-QA-2025-valbormida.pdf",
         "archive": "https://dati.regione.liguria.it/dataset/ds-659",
         "region": "https://www.regione.liguria.it/components/com_publiccompetitions/includes/download.php?id=78699%3Aqualita-aria-2025.pdf"}
UNITS = {"ng/m3": "ng/m³", "microg/m3": "µg/m³", "mg/m3": "mg/m³"}
SUBSTANCE = {"B(a)P": "BaP", "PM2.5": "PM2.5"}
FOUR = ["Bragno","Mazzucca","Bivio Farina","Villa Sanguinetti"]
NINE = list(range(2017, 2026))
VALUE = re.compile(r'(\d+(?:[.,]\d+)?)\s*(?:µg|ng)/\s*m3|\bn\.d\.?\b')
# Each group of nine data cells follows the physical station order printed in the table.
TABLES = {
    37: [("SO2", "annual_hourly_max", FOUR[0]), ("SO2", "annual_daily_max", FOUR[0]),
         ("SO2", "annual_hourly_max", FOUR[1]), ("SO2", "annual_daily_max", FOUR[1])],
    38: [("NO2","annual_mean",s) for s in FOUR],
    39: [("PM10","annual_mean",s) for s in FOUR],
    40: [("PM2.5","annual_mean",s) for s in FOUR] + [("C6H6","annual_mean",s) for s in (FOUR[0],FOUR[1],FOUR[3])],
    41: [("BaP","annual_mean",s) for s in FOUR+["Cosseria","Carcare–Cornareto"]],
}
def short_name(label):
    symbol = re.search(r'\(([^()]+)\)\s*:', label)[1]
    return SUBSTANCE.get(symbol, symbol)

def read_report(path):
    pages = subprocess.check_output(["pdftotext", "-layout", str(path), "-"]).decode().split("\f")
    for page, keys in TABLES.items():
        rows = []
        for line in pages[page-1].splitlines():
            if page in (38,39) and "LIMITE ANNUALE" not in line:
                continue
            cells = list(VALUE.finditer(line))
            if len(cells) >= 9:
                rows.append([float(m[1].replace(",",".")) if m[1] else None for m in cells[-9:]])
        if len(rows) != len(keys):
            raise ValueError(f"Report structure changed on page {page}: found {len(rows)} rows; expected {len(keys)}")
        for (symbol,metric,station), values in zip(keys, rows, strict=True):
            for year,value in zip(NINE, values, strict=True):
                if value is not None:
                    yield station,symbol,metric,year,value,("ng/m³" if symbol=="BaP" else "µg/m³"),"report",page

def build(source, dest):
    dest.mkdir(parents=True,exist_ok=True)
    data, conflicts, full = {}, [], []
    def add(station,symbol,metric,year,value,unit,src,page):
        key = station,symbol,metric,year
        row = dict(station=station,pollutant=symbol,metric=metric,year=year,value=value,unit=unit,source=src,page=page)
        if key in data:
            prev=data[key]
            if prev["value"]!=value or prev["unit"]!=unit:
                conflicts.append(dict(selected=row, alternate=prev))
        data[key]=row

    for r in read_report(source / "arpal25.pdf"):
        add(*r)
    with ZipFile(source/"rqa.zip") as z:
        with z.open("rqa_indicatori_aa.csv") as f:
            for r in csv.DictReader(io.TextIOWrapper(f, encoding="utf-8-sig")):
                if r["cod_ubic"] not in IDS or not 2017 <= int(r["anno"]) <= 2025:
                    continue
                full.append(r)
                label=r["nome_indicatore"]
                if not label.endswith("valore media annuale"):
                    continue
                sym=short_name(label)
                if sym=="C6H6": # The archive labels benzene mg/m3; keep as-is only in the raw-indicator export.
                    continue
                add(IDS[r["cod_ubic"]], sym,"annual_mean",int(r["anno"]),float(r["valore_format"]),UNITS[r["sigla_mis"]],"archive",None)
    region = json.loads((Path(__file__).with_name("region-2025.json")).read_text())
    for item in region:
        for station,v in item["stations"].items():
            add(station,item["pollutant"],item["metric"],2025,v,item["unit"],"region",item["page"])
    rows=[data[k] for k in sorted(data)]
    payload={"source_urls":CHECK,"years":NINE,"rows":rows,"conflicting_numeric_cells":conflicts}
    (dest/"annual-measurements.json").write_text(json.dumps(payload,ensure_ascii=False,indent=2)+"\n")
    for name, records in [("annual-measurements",rows),("regional-indicators-verbatim",full)]:
        with (dest/(name+".csv")).open("w",newline="") as f:
            writer=csv.DictWriter(f, fieldnames=records[0].keys()); writer.writeheader(); writer.writerows(records)
    return rows, conflicts

if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__); p.add_argument("source",type=Path);p.add_argument("output",type=Path)
    opt=p.parse_args();rows,conflicts=build(opt.source,opt.output)
    print(len(rows),Counter(r["metric"] for r in rows),len(conflicts),"numeric disagreements retained")
