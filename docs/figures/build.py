"""Rebuild README and social preview figures. Dependencies: rdkit, resvg-py."""
import csv
import json
import math
from html import escape
from pathlib import Path
from rdkit import Chem
from rdkit.Chem.Draw import rdMolDraw2D as md
from resvg_py import svg_to_bytes

HERE = Path(__file__).resolve().parent
DATA = HERE.parents[1]/"tests/cdk2_validation"
PAPER, INK, SOFT, RULE = "#f8f5ed", "#122e36", "#435e62", "#c1c9bf"
DARK, LIGHT, MINT, TEAL, RUST = "#102e35", "#f8f5ed", "#a8ebcb", "#12665f", "#a5442a"
SANS, SERIF, MONO = "Arial, sans-serif", "Georgia, serif", "Consolas, monospace"


def read(p):
    return json.loads(p.read_text(encoding="utf-8"))


class Art:
    def __init__(self,w,h,title,desc,bg=PAPER):
        self.w,self.h=w,h
        self.s=[f'<svg xmlns="http://www.w3.org/2000/svg" width="{w}" height="{h}" viewBox="0 0 {w} {h}" role="img" aria-labelledby="title desc"><title id="title">{escape(title)}</title><desc id="desc">{escape(desc)}</desc>',
                f'<rect width="{w}" height="{h}" fill="{bg}"/>']
    def text(self,x,y,t,size,color=INK,font=SANS,weight=400,anchor="start",space=0):
        self.s.append(f'<text x="{x}" y="{y}" font-family="{font}" font-size="{size}" font-weight="{weight}" text-anchor="{anchor}" letter-spacing="{space}" fill="{color}">{escape(str(t))}</text>')
    def line(self,x,y,x2,y2,color=RULE,width=1,dash=""):
        self.s.append(f'<line x1="{x}" y1="{y}" x2="{x2}" y2="{y2}" stroke="{color}" stroke-width="{width}" stroke-dasharray="{dash or "none"}"/>')
    def circle(self,x,y,r,fill,stroke="none",width=1,opacity=1):
        self.s.append(f'<circle cx="{x:.2f}" cy="{y:.2f}" r="{r}" fill="{fill}" stroke="{stroke}" stroke-width="{width}" opacity="{opacity}"/>')
    def diamond(self,x,y,r):
        self.s.append(f'<path d="M{x:.2f} {y-r:.2f}l{r} {r} -{r} {r} -{r} -{r}Z" stroke="{RUST}" stroke-width="1.8" fill="{PAPER}"/>')
    def save(self,name):
        svg="\n".join(self.s+["</svg>"])
        (HERE/(name+".svg")).write_text(svg,encoding="utf-8")
        (HERE/(name+".png")).write_bytes(svg_to_bytes(svg_string=svg))


def cover():
    a=Art(1280,640,"DoQSh","QSAR modellerinin bilimsel denetimi. CDK2 veri kümesinden CHEMBL260416 molekülünün iki boyutlu yapısı.",DARK)
    a.text(72,77,"D O Q S H    /    A Ç I K   K A Y N A K",17,MINT,MONO)
    a.line(72,108,1208,108,"#44615f")
    a.text(65,289,"DoQSh",151,LIGHT,SERIF)
    a.text(73,375,"QSAR modellerinin",54,LIGHT,SANS,700)
    a.text(73,440,"bilimsel denetimi",54,LIGHT,SANS,700)
    a.text(76,506,"Veri sızıntısı, model doğrulama ve belirsizlik",24,"#c2d4cc")
    x,y,w,h=699,146,509,369
    for i in range(0,w,32): a.line(x+i,y,x+i,y+h,"#24434a")
    for i in range(0,h,32): a.line(x,y+i,x+w,y+i,"#24434a")
    for xx,yy,dx,dy in [(x,y,1,1),(x+w,y,-1,1),(x,y+h,1,-1),(x+w,y+h,-1,-1)]:
        a.line(xx,yy,xx+dx*17,yy,MINT,2);a.line(xx,yy,xx,yy+dy*17,MINT,2)
    with (DATA/"source/cdk2_ic50.csv").open(encoding="utf-8-sig",newline="") as f:
        row=next(r for r in csv.DictReader(f) if r["ID"]=="CHEMBL260416")
    mol=Chem.MolFromSmiles(row["SMILES"])
    drawer=md.MolDraw2DSVG(w,h);opt=drawer.drawOptions()
    opt.clearBackground=False;opt.bondLineWidth=2.6;opt.padding=.10
    opt.setAtomPalette({-1:(.94,.97,.91),6:(.94,.97,.91),7:(.57,.89,.86),8:(1,.65,.47),35:(.81,.9,.53)})
    md.PrepareAndDrawMolecule(drawer,mol);drawer.FinishDrawing()
    import re
    fragment=re.sub(r"^.*?<svg\b[^>]*>","",drawer.GetDrawingText(),count=1,flags=re.S).rsplit("</svg>",1)[0]
    a.s.append(f'<g transform="translate({x},{y})">{fragment}</g>')
    a.line(72,558,1208,558,"#44615f")
    a.text(73,597,"Doğrulama örneği  /  CDK2",23,LIGHT)
    a.text(1208,597,"ChEMBL   /   CHEMBL260416",20,MINT,MONO,anchor="end")
    a.save("doqsh-cover")


def base(title,desc,num,label):
    a=Art(1120,652,title,desc)
    a.text(48,51,"DoQSh",27,INK,SERIF,700)
    a.text(165,50,"CDK2  /  MODEL DENETİMİ",17,SOFT,MONO)
    a.text(1072,50,f"{num}  /  {label}",17,TEAL,MONO,anchor="end")
    a.line(48,72,1072,72)
    return a


def leakage():
    r=read(DATA/"cases/C_sizinti_svr/rapor/audit.json")
    pts=[v for v in r["records"] if v["split"]=="test"]
    dup=[v for v in pts if v["matching_train_rows"]]
    n=len(pts); k=len(dup)
    m=next(len(e["heldout"]) for e in r["fit_trace"]["events"] if e["stage"]=="StandardScaler")
    a=base("C vakasında eğitim ve test örtüşmesi",f"Ölçülen ve tahmin edilen pIC50. {n} test molekülünün {k} tanesi eğitimde de var.", "01","SIZINTI")
    a.text(48,133,"Eğitim ve test nerede kesişti?",49,INK,SERIF)
    a.text(48,170,"C vakası  ·  Bilerek sızıntı eklenmiş RBF-SVR modeli",22,SOFT)
    vals=[v[q] for v in pts for q in ("observed","submitted")]
    low=2*math.floor((min(vals)-.05)/2);high=2*math.ceil((max(vals)+.05)/2)
    x0,y0,side=108,523,295
    X=lambda v:x0+(v-low)*side/(high-low)
    Y=lambda v:y0-(v-low)*side/(high-low)
    a.text(x0,208,"Tahmin edilen pIC50",18,INK,SANS,700)
    for v in range(low,high+1,2):
        a.line(X(v),y0-side,X(v),y0);a.line(x0,Y(v),x0+side,Y(v))
        a.text(X(v),y0+25,v,17,SOFT,anchor="middle");a.text(x0-12,Y(v)+6,v,17,SOFT,anchor="end")
    a.line(x0,y0,x0+side,y0-side,SOFT,1.5,"5 5")
    for p in pts:
        if not p["matching_train_rows"]: a.circle(X(p["observed"]),Y(p["submitted"]),3.1,TEAL,opacity=.52)
    for p in dup:a.diamond(X(p["observed"]),Y(p["submitted"]),4.4)
    a.text(x0+side/2,578,"Ölçülen pIC50",19,INK,SANS,700,"middle")
    a.line(481,211,481,568)
    a.text(525,242,"YAPI ÖRTÜŞMESİ",17,RUST,MONO,700,space=1)
    a.text(520,315,str(k),80,RUST,SERIF)
    a.text(525,353,"test molekülü eğitimde de bulundu.",27)
    a.line(525,383,1055,383)
    a.text(525,420,"ÖLÇEKLEYİCİNİN EĞİTİM KAYDI",17,TEAL,MONO,700,space=.7)
    a.text(520,494,str(m),80,TEAL,SERIF)
    a.text(525,532,"test satırı ölçekleyiciye girdi.",27)
    a.line(48,598,1072,598)
    a.circle(60,625,4,TEAL);a.text(74,632,"Diğer test kayıtları",17)
    a.diamond(302,625,5);a.text(317,632,"Eğitimde de bulunanlar",17)
    a.line(663,625,694,625,SOFT,2,"5 4");a.text(706,632,"Tahmin = ölçüm",17)
    a.save("cdk2-leakage")


def coverage():
    data=read(DATA/"intervals-results.json")["B"]
    a=base("Eğitim verisine uzak moleküllerde kapsama","B vakasında aynı uzak test grubunda iki kalibrasyon yönteminin kapsaması ve ortalama aralık genişliği.", "02","BELİRSİZLİK")
    a.text(48,134,"Uzak moleküllerde aralık kapsaması",46,INK,SERIF)
    n=data["global"]["groups"]["far"]["n"]
    a.text(48,172,f"B vakası  ·  Eğitim verisine benzerliği düşük aynı {n} test molekülü",22,SOFT)
    a.line(48,201,1072,201)
    a.text(48,245,"Kalibrasyon yöntemi",20,SOFT)
    a.text(440,245,"Kapsanan ölçüm",20,SOFT)
    a.text(794,245,"Ortalama tam genişlik",20,SOFT)
    for i,(name,label,col) in enumerate([("global","Ortak aralık",INK),("similarity","Gruba özgü aralık",TEAL)]):
        g=data[name]["groups"]["far"]; t=322+i*130
        a.text(48,t,label,32,col,SERIF)
        a.text(440,t,f"{g['covered']} / {g['scored']}",47,col,SANS,700)
        a.text(794,t,f"{g['mean_width']:.2f}".replace(".",","),47,col,SANS,700)
        a.text(909,t,"pIC50",21,SOFT)
        for j in range(g["n"]):
            xx=442+(j%28)*8.3;yy=t+27+(j//28)*10
            a.circle(xx,yy,2.7,col if j<g["covered"] else PAPER,col,1)
        a.line(48,t+70,1072,t+70)
    a.text(48,570,"Daha geniş aralık, üç ek ölçümü kapsadı.",32,INK,SERIF)
    a.text(48,617,"Hedef %90 kapsama. Uzak grup: en yakın eğitim molekülüyle Tanimoto < 0,70.",19,SOFT)
    a.save("cdk2-coverage")


if __name__=="__main__":
    cover();leakage();coverage()
