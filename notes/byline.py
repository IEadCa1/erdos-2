"""Add the author line and disclosure to the five typeset Chinese notes.

Run on the original outputs of proofs/tex/finish_pdf.py, in a directory
containing those PDFs. With no arguments the files next to this script are
used. Files already credited to the author are left alone. Only supplied
PDFs are rewritten. The archived TeX sources remain unchanged.
"""
from pathlib import Path
from io import BytesIO
import sys
import os
from reportlab.pdfgen.canvas import Canvas
from reportlab.lib.colors import HexColor
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
from pypdf import PdfReader, PdfWriter

AUTHOR="Taiheng Zhou (周泰亨)"


def credit(path):
    original=path.read_bytes()
    reader=PdfReader(BytesIO(original),strict=True)
    if reader.metadata.author==AUTHOR:
        return
    if reader.metadata.author!="OpenAI Codex · research draft":
        raise ValueError(f"Unexpected source metadata in {path.name}")
    if "Byline" not in pdfmetrics.getRegisteredFontNames():
        pdfmetrics.registerFont(TTFont("Byline",os.environ.get("NOTE_CJK",r"C:\Windows\Fonts\msyh.ttc"),subfontIndex=0))
    writer=PdfWriter()
    writer.clone_document_from_reader(reader)
    writer.add_metadata({"/Author":AUTHOR,"/Subject":reader.metadata.subject+" · Prepared with assistance from OpenAI Codex"})
    page=writer.pages[0]
    w,h=map(float,(page.mediabox.width,page.mediabox.height))
    margin=73.7 if "02-" in path.name else 65.2
    buffer=BytesIO()
    c=Canvas(buffer,pagesize=(w,h),initialFontName="Byline",invariant=1)
    c.setFont("Byline",9)
    c.setFillColor(HexColor("#173344"))
    c.drawString(margin,h-63,"周泰亨   /   Taiheng Zhou")
    c.setFont("Byline",8)
    c.setFillColor(HexColor("#496173"))
    c.drawRightString(w-margin,h-63,"OpenAI Codex 协助完成")
    c.save()
    buffer.seek(0)
    page.merge_page(PdfReader(buffer).pages[0])
    data=BytesIO()
    writer.write(data)
    data.seek(0)
    result=PdfReader(data,strict=True)
    if result.metadata.author!=AUTHOR or len(result.pages)!=len(reader.pages):
        raise ValueError("Failed to preserve the note")
    path.write_bytes(data.getvalue())


if __name__=='__main__':
    files=[Path(s) for s in sys.argv[1:]] or sorted(Path(__file__).parent.glob("C90-0*.pdf"))
    for path in files:credit(path)
