"""Optional: convert the original vector Figure1 PDF to vector EPS.
Normal replication copies the bundled EPS and does not need these dependencies.
Optional packages: pymupdf==1.26.7, svglib==1.5.1, reportlab.
No empirical network is invented: all drawing paths come from the supplied PDF.
Text outlines preserve the original glyphs independently of installed fonts.
"""
import io,argparse
from pathlib import Path
import pymupdf
from svglib.svglib import svg2rlg
from reportlab.graphics import renderPS,renderPDF
from paths import ROOT
p=argparse.ArgumentParser();p.add_argument('--preview-pdf',type=Path);a=p.parse_args()
source=ROOT/'reference/figures/Figure1.pdf'
doc=pymupdf.open(source);assert len(doc)==1
page=doc[0]
assert len(page.get_images(full=True))==0,'Expected original vector-only schematic'
svg=page.get_svg_image(text_as_path=True)
drawing=svg2rlg(io.BytesIO(svg.encode()))
assert drawing is not None and drawing.width>0 and drawing.height>0
out=ROOT/'reference/figures/Figure1.eps'
renderPS.drawToFile(drawing,str(out))
if a.preview_pdf:renderPDF.drawToFile(drawing,str(a.preview_pdf))
assert out.read_bytes().startswith(b'%!PS-Adobe-3.0 EPSF-3.0')
print(out)
