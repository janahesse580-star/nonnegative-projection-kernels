"""Audit PDF navigation/embedded fonts and reproduce the paper from its source.

Optional. Requires pypdf and pypdfium2. Rebuilding uses a pre-populated
Tectonic cache. --output must be a NEW directory outside the release.
"""
from __future__ import annotations
import argparse
import os
from hashlib import sha256
import logging
from pathlib import Path
import re
import shutil
import subprocess
import tempfile

from pypdf import PdfReader
import pypdfium2 as pf

logging.getLogger("pypdf").setLevel(logging.ERROR)
BASE=Path(__file__).resolve().parents[1]
SRC=BASE/"paper"
PAGES={"CompletePaper":164, "Summary-zh":10}

def require(ok,msg):
    if not ok:
        raise ValueError(msg)

def inspect(path):
    r=PdfReader(path)
    count=len(r.pages)
    require(count==PAGES[path.stem],f"page count: {path.name}")
    dest=r.named_destinations
    nums={p.indirect_reference.idnum:i for i,p in enumerate(r.pages)}
    def resolve(x):
        if hasattr(x,"get_object"):
            x=x.get_object()
        if isinstance(x,str):
            x=dest[str(x)]
        i=r.get_destination_page_number(x) if hasattr(x,"page") else nums[x[0].idnum]
        require(i is not None and 0<=i<count,f"destination: {x!r}")
        return i+1
    for x in dest.values():
        resolve(x)
    def outline(items):
        for item in items:
            if isinstance(item,list):
                yield from outline(item)
            else:
                yield resolve(item)
    toc=list(outline(r.outline))
    if path.stem=="CompletePaper":
        starts=[resolve(x) for x in r.outline if not isinstance(x,list)]
        require(starts==[1,2,3,4,40,54,65,80,98,109,138,145,156],"chapter index")
    links=urls=0
    seen=set()
    fonts=set()
    for page in r.pages:
        for ann in page.get("/Annots",[]):
            a=ann.get_object()
            if a.get("/Subtype")!="/Link":
                continue
            if a.get("/Dest"):
                target=a["/Dest"]
            else:
                action=a["/A"].get_object()
                if action.get("/URI"):
                    require(str(action["/URI"]).startswith(("http:","https:","mailto:")),
                            "unexpected external URI")
                    urls+=1
                    continue
                target=action["/D"]
            resolve(target)
            links+=1
        for ref in page["/Resources"]["/Font"].get_object().values():
            font=ref.get_object()
            if ref.idnum in seen:
                continue
            seen.add(ref.idnum)
            for child in font.get("/DescendantFonts",[font]):
                ft=child.get_object()
                d=ft["/FontDescriptor"]
                keys=[k for k in ("/FontFile","/FontFile2","/FontFile3") if k in d]
                require(keys and len(d[keys[0]].get_data())>0,"missing font")
                fonts.add(str(ft["/BaseFont"]))
    require(bool(fonts),"empty font list")
    return f"fonts={len(fonts)} bookmarks={len(toc)} internal={links} web={urls}"

def build(name,root):
    folder=root/name
    folder.mkdir()
    tex=Path(shutil.copyfile(SRC/(name+".tex"),folder/(name+".tex")))
    cmd=["tectonic","-X","compile",tex.name,"--only-cached","--keep-logs"]
    env={**os.environ,"SOURCE_DATE_EPOCH":"1798329600","FORCE_SOURCE_DATE":"1"}
    p=subprocess.run(cmd,cwd=folder,env=env,stdout=subprocess.PIPE,stderr=subprocess.STDOUT,
                     encoding="utf8",errors="replace")
    (folder/"terminal.txt").write_text(p.stdout,encoding="utf8")
    require(not p.returncode,p.stdout[-1600:])
    log=tex.with_suffix(".log").read_text(encoding="utf8",errors="replace")
    issues=[x for x in log.splitlines() if re.search(
        r"Overfull|Missing character|undefined references|multiply defined|"
        r"LaTeX Error|Package .* Error|Citation .* undefined|Reference .* undefined",x)]
    require(not issues,f"{name}: {issues}")
    return tex.with_suffix(".pdf")

def bitmap(page):
    obj=page.render(scale=1.5)
    data=(obj.width,obj.height,bytes(obj.buffer))
    obj.close()
    return data

def check_pages(path,other):
    f=pf.PdfDocument(path)
    g=pf.PdfDocument(other) if other else None
    count=len(f)
    require(count==PAGES[path.stem],"PDFium page count")
    if g is not None:
        require(len(g)==count,"rebuilt page count")
    digest=sha256()
    for i in range(count):
        page=f[i]
        t=page.get_textpage()
        s=t.get_text_bounded()
        t.close()
        require("??" not in s and len(s)>80,f"unresolved text: {path.stem} {i+1}")
        data=bitmap(page)
        if g is not None:
            p=g[i]
            require(bitmap(p)==data,f"different pixels: {path.stem} page {i+1}")
            p.close()
        digest.update(data[2])
        page.close()
    f.close()
    if g is not None:
        g.close()
    return digest.hexdigest()

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--inspect-only",action="store_true")
    parser.add_argument("--output",type=Path)
    opts=parser.parse_args()
    for ext in (".tex",".pdf"):
        require({p.stem for p in SRC.glob("*"+ext)}==set(PAGES),"mismatched paper files")
    root=None
    if not opts.inspect_only:
        if opts.output:
            root=opts.output.resolve()
            require(not root.is_relative_to(BASE),"choose an empty path outside the package")
            root.mkdir(exist_ok=False)
        else:
            root=Path(tempfile.mkdtemp(prefix="retypeset-",dir=BASE.parent))
        print("Build folder",root.name)
        print("Tectonic",subprocess.check_output(["tectonic","--version"]).decode().strip())
    print("pypdfium2",pf.PYPDFIUM_INFO,"PDFium",pf.PDFIUM_INFO)
    print("Raster: 108 dpi. SHA-256 of the pixel buffers in page order.")
    for name,n in PAGES.items():
        path=SRC/(name+".pdf")
        info=inspect(path)
        rebuilt=build(name,root) if root else None
        if rebuilt:
            require(inspect(rebuilt)==info,"navigation and fonts after rebuild")
        digest=check_pages(path,rebuilt)
        print(name,n,info,"pixels",digest,flush=True)
    print("PASS",len(PAGES),"PDFs",sum(PAGES.values()),"pages",
          "embedded fonts and navigation", "rebuilt pixel agreement" if root else "inspection only")

if __name__=="__main__":
    main()
