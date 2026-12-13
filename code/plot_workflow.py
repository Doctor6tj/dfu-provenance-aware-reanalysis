"""Render Figure 1 from the recorded layout and audit data."""
from pathlib import Path
import argparse, json, csv
import xml.etree.ElementTree as et
import cairosvg
from render_layout import make_svg
p=argparse.ArgumentParser()
p.add_argument("directory", type=Path)
p.add_argument("--preview",action="store_true")
args=p.parse_args()
folder=args.directory
folder.mkdir(parents=True,exist_ok=True)
d=Path(__file__).resolve().parents[1]/"data"
layout=json.loads((d/"workflow.json").read_text("utf8"))
facts=dict(list(csv.reader((d/"cross_summary.csv").open(encoding="utf8")))[1:])
assert int(float(facts["common_entrez_genes"]))==22318 and int(float(facts["genes_meeting_numerical_criteria"]))==1496
svg=et.fromstring(make_svg(layout))
w=layout["publication"]["target_width_mm"]
h=w*layout["canvas"]["height_px"]/layout["canvas"]["width_px"]
svg.set("width",f"{w:.6f}mm")
svg.set("height",f"{h:.6f}mm")
body=et.tostring(svg,encoding="utf-8")
dpi=200 if args.preview else 600
cairosvg.svg2png(bytestring=body,write_to=str(folder/"Figure_1.png"),output_width=round(w*dpi/25.4),output_height=round(h*dpi/25.4))
if not args.preview:
 (folder/"Figure_1.svg").write_bytes(body)
 cairosvg.svg2pdf(bytestring=body,write_to=str(folder/"Figure_1.pdf"))
