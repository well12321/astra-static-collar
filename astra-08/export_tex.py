"""Emit an independent single-language TeX directory from this manuscript.

This handles the two named preamble switches and balanced Bi groups used by
Astra 08. It is intentionally not a general TeX processor. No shell commands.
"""
from pathlib import Path
import argparse,re,shutil
root=Path(__file__).resolve().parent

def select(source,index):
    buf=[]
    position=0
    token=r'\Bi{'
    while True:
        offset=source.find(token,position)
        if offset<0:return ''.join(buf)+source[position:]
        buf.append(source[position:offset])
        p=offset+3
        for language in range(2):
            while p<len(source) and source[p].isspace():p+=1
            if source[p]!='{':raise ValueError('Expected a bilingual argument.')
            p+=1
            start=p;depth=1
            while depth:
                if source[p]=='\\' and source[p+1] in '{}\\':
                    p+=2;continue
                depth+=(source[p]=='{')-(source[p]=='}')
                p+=1
            if language==index:buf.append(select(source[start:p-1],index))
        position=p

def source_for(lang):
    chinese=lang=='ZH'
    body=(root/'paper.tex').read_text(encoding='utf8').splitlines()
    preamble=[r'\documentclass[11pt,a4paper]{article}',
              '% Astra 08. Independent '+lang+' manuscript. Typeset using XeLaTeX and BibTeX.']
    keep=True
    for line in body[1:]:
        if line==r'\ifdefined\AstraZH':keep=chinese;continue
        if line==r'\else':keep=not chinese;continue
        if line==r'\fi':keep=True;continue
        if not keep or line.strip().startswith(r'\long\def\Bi'):continue
        m=re.fullmatch(r'\\input\{(ms/[a-z_]+)\}',line)
        if m:
            part=(root/(m[1]+'.tex')).read_text(encoding='utf8')
            preamble.append('% --- '+m[1]+' ---')
            preamble.append(part.rstrip())
        else:preamble.append(line)
    doc=select('\n'.join(preamble)+'\n',int(chinese))
    for marker in (r'\Bi{',r'\AstraZH',r'\input{ms/'):
        if marker in doc:raise ValueError(marker)
    if not chinese and re.search('[\u3400-\u9fff]',doc):raise ValueError('Unexpected language')
    return doc

def export(lang,destination):
    if destination.resolve().is_relative_to(root):
        raise ValueError('Choose a new directory outside the source tree.')
    body=source_for(lang)
    destination.mkdir(parents=True,exist_ok=False)
    (destination/'main.tex').write_text(body,encoding='utf8',newline='\n')
    for name in ('JHEP.bst','jheppub.sty','references.bib'):
        shutil.copyfile(root/name,destination/name)
    bib=root/'bibliography'/('Astra-08-'+lang+'.bbl')
    if bib.exists():shutil.copyfile(bib,destination/'main.bbl')
    shutil.copytree(root/'fig',destination/'fig')
    print('Wrote',lang,destination)
if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("language",choices=("EN","ZH"))
    parser.add_argument("directory",type=Path)
    opt=parser.parse_args()
    export(opt.language,opt.directory)
