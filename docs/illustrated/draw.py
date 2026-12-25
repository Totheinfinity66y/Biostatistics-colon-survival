import fitz, re,html
from pathlib import Path
from fontTools.ttLib import TTFont
from fontTools import subset
import pandas as pd,numpy as np
import os
from tempfile import TemporaryDirectory
from xml.etree import ElementTree as ET
HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
out = HERE / 'build' / 'Colon_Survival_Illustrated_A1'
out.parent.mkdir(exist_ok=True)
temp = TemporaryDirectory()
font_dirs = [
    HERE / 'fonts',
    Path('/usr/share/fonts/opentype/noto'),
    Path('/usr/share/fonts/truetype/artifacts/lato'),
    Path('/usr/share/fonts/truetype/lato'),
    Path(os.environ.get('WINDIR', 'C:/Windows')) / 'Fonts',
    Path.home() / 'AppData/Local/Microsoft/Windows/Fonts',
    Path('/Library/Fonts'), Path.home() / 'Library/Fonts',
]
if os.environ.get('POSTER_FONT_DIR'):
    font_dirs.insert(0, Path(os.environ['POSTER_FONT_DIR']))

def find_font(*names):
    for folder in font_dirs:
        for name in names:
            if (folder / name).is_file():
                return str(folder / name)
    raise FileNotFoundError(f"Place {names[0]} in {HERE / 'fonts'} or set POSTER_FONT_DIR")

# Coordinates are in design units. K maps them to PDF points on a portrait A1 sheet.
W=1200;H=W*841/594;K=594*72/25.4/W
paper='FFFFFF';ink='0F2F43';green='007667';mist='E5F5F0';dim='405A6C';obs='B45236';grid='D4E2E3';coral='B74923';paleblue='EDF4F6'
url='https://github.com/Totheinfinity66y/Biostatistics-colon-survival'
font={}
for i,w in enumerate(['Regular','Bold']):
 f=TTFont(find_font('NotoSansCJK-'+w+'.ttc'),fontNumber=2)
 s=subset.Subsetter(options=subset.Options(retain_gids=True))
 s.populate(text=Path(__file__).read_text(encoding='utf-8')+''.join(chr(i) for i in range(32,128)))
 s.subset(f)
 font[f'cn{i}']=str(Path(temp.name)/f'cn{i}.otf')
 f.save(font[f'cn{i}'])
 f.close()
 font[f'en{i}']=find_font('Lato-'+w+'.ttf','Lato_'+['400Regular','700Bold'][i]+'.ttf')
F={k:fitz.Font(fontfile=v) for k,v in font.items()}
pdf=fitz.open()
p=pdf.new_page(width=W*K,height=H*K)
for k,v in font.items():p.insert_font(fontname=k,fontfile=v)
svg=[f'<svg xmlns="http://www.w3.org/2000/svg" xmlns:xlink="http://www.w3.org/1999/xlink" width="594mm" height="841mm" viewBox="0 0 {W} {H}">']
def C(c):return tuple(int(c[i:i+2],16)/255 for i in [0,2,4])
def rect(x,y,w,h,c):
 p.draw_rect(fitz.Rect(x*K,y*K,(x+w)*K,(y+h)*K),color=None,fill=C(c),width=0)
 svg.append(f'<rect x="{x}" y="{y}" width="{w}" height="{h}" fill="#{c}"/>')
def stroke(pts,c,l=1.5):
 p.draw_polyline([(a*K,b*K) for a,b in pts],color=C(c),width=l*K,lineCap=1,lineJoin=1)
 q=' '.join(f'{a:.4f},{b:.4f}' for a,b in pts)
 svg.append(f'<polyline points="{q}" fill="none" stroke="#{c}" stroke-width="{l}" stroke-linecap="round" stroke-linejoin="round"/>')
def line(x,y,u,v,c=grid,l=1.5): stroke([(x,y),(u,v)],c,l)
def dot(x,y,r,c):
 p.draw_circle((x*K,y*K),r*K,color=C(paper),fill=C(c),width=1.5*K)
 svg.append(f'<circle cx="{x}" cy="{y}" r="{r}" fill="#{c}" stroke="white" stroke-width="1.5"/>')
def T(x,y,txt,size=25,c=ink,b=0,align='l',limit=None,link=None):
 assert size>=24
 en=not re.search('[^\x00-\x7f−–×≥]',txt)
 key=('en' if en else 'cn')+str(b)
 w=F[key].text_length(txt,fontsize=size)
 if (limit and w>limit) or (align=='l' and x+w>1160):print('WIDTH',txt,round(w),limit)
 x-={'l':0,'m':w/2,'r':w}[align]
 assert x>=0
 p.insert_text((x*K,y*K),txt,fontsize=size*K,fontname=key,color=C(c))
 family='Lato, Arial, sans-serif' if en else 'Noto Sans CJK SC, Microsoft YaHei, PingFang SC, sans-serif'
 if link:
  p.insert_link({'kind':fitz.LINK_URI,'from':fitz.Rect(x*K,(y-size)*K,(x+w)*K,(y+5)*K),'uri':link})
  svg.append(f'<a xlink:href="{html.escape(link)}">')
 svg.append(f'<text x="{x}" y="{y}" font-size="{size}" font-weight="{700 if b else 400}" fill="#{c}" font-family="{family}" textLength="{w:.2f}" lengthAdjust="spacingAndGlyphs" xml:space="preserve">{html.escape(txt)}</text>')
 if link:svg.append('</a>')
def group(name):svg.append(f'<g id="{name}">')
def end():svg.append('</g>')
def rd(n):return pd.read_csv(ROOT / 'results' / f'{n}.csv')
d=pd.read_csv(ROOT / 'data' / 'os.csv')
yr=rd('year5').set_index(['group','rx'])
abs5=rd('absolute').query("arm=='Lev+5FU'").set_index('group')
sensitivity=rd('sensitivity')
boot=rd('bootstrap').iloc[0]
assert len(d)==929 and d.id.nunique()==929 and d.status.sum()==452
assert len(d.dropna(subset=['nodes']))==911 and d.nodes.eq(4).sum()==84
# Validate the fixed text and the ordering of the two threshold estimates.
assert list(sensitivity.scenario.iloc[2:4]) == ['Count >4', 'Count >=4']
assert list(abs5.loc['high_minus_low',['lower','upper']].astype(float).round(1)) == [-14.8,19.0]
assert [round(v,1) for v in (boot.estimate_pp,boot.lower,boot.upper)] == [7.4,-3.8,18.5]
def num(a,plus=False):
 return (f'{a:+.1f}' if plus else f'{a:.1f}').replace('-','−')
def interval(a):
 return f'{num(a.lower)} 至 {num(a.upper)}'
# At tied times all deaths use the risk set immediately before that time.
def kmchart(x,y,node):
 w,h=352,215
 for pc in [0,25,50,75,100]:
  v=y+h-h*pc/100
  line(x,v,x+w,v,grid,1.25)
  T(x-12,v+8,str(pc)+'%',24,dim,0,'r')
 for t in range(6):T(x+w*t/5,y+h+35,str(t),24,dim,0,'m')
 for r,c in [('Obs',obs),('Lev+5FU',green)]:
  a=d[(d.node4==node)&(d.rx==r)].groupby('time').status.agg(['size','sum'])
  n=a['size'].sum()
  surv=1.;pts=[(x,y)]
  for t,row in a.iterrows():
   if t>5*365.25:break
   if row['sum']:
    tpos=x+w*(t/365.25/5)
    pts.append((tpos,y+(1-surv)*h))
    surv*=1-row['sum']/n
    pts.append((tpos,y+(1-surv)*h))
   n-=row['size']
  assert abs(surv-yr.loc[(f'node{node}',r),'S'])<1e-8
  v=y+h*(1-surv);pts.append((x+w,v))
  stroke(pts,c,3.65);dot(x+w,v,6,c)
  T(x+w+13,v+(4 if r=='Lev+5FU' else 13),f'{100*surv:.1f}%',27,c,1)
def CI(x,y,est,lo,hi,c):
 line(x(lo),y,x(hi),y,c,4)
 for a in [lo,hi]:line(x(a),y-9,x(a),y+9,c,2.6)
 dot(x(est),y,9,c)
import base64
from math import sin,cos,pi
def art(x,y,w):
 fn=HERE / 'assets' / 'colon_lymph_nodes_infusion.png'
 raw=fn.read_bytes()
 h=w*2/3
 p.insert_image(fitz.Rect(x*K,y*K,(x+w)*K,(y+h)*K),stream=raw)
 svg.append(f'<image x="{x}" y="{y}" width="{w}" height="{h}" xlink:href="data:image/png;base64,{base64.b64encode(raw).decode()}"/>')
def shape(x,y,ang,st,op,colour,fill=None,width=2):
 def tr(a,b):
  angle=ang*pi/180
  return (x+(a*cos(angle)-b*sin(angle)),y+(a*sin(angle)+b*cos(angle)))
 def fp(pt):return tuple(z*K for z in tr(*pt))
 sh=p.new_shape()
 first=st
 code='M %.3f %.3f '%tr(*st)
 for A,B,E in op:
  sh.draw_bezier(fp(st),fp(A),fp(B),fp(E))
  code+='C %.3f %.3f %.3f %.3f %.3f %.3f '%(*tr(*A),*tr(*B),*tr(*E))
  st=E
 sh.finish(width=width*K,lineCap=1,lineJoin=1,closePath=fill!=None,color=C(colour),fill=C(fill) if fill else None)
 sh.commit()
 svg.append(f'<path d="{code}" stroke="#{colour}" fill="{("#"+fill) if fill else "none"}" stroke-linecap="round" stroke-linejoin="round" stroke-width="{width}"/>')
def node(x,y,ang):
 shape(x,y,ang,(-26,4),[((-25,-23),(16,-29),(26,-8)),((33,7),(19,24),(7,15)),((1,10),(-1,9),(-7,15)),((-19,24),(-27,15),(-26,4))],green,'8AD7C3',2.2)
 shape(x,y,ang,(-18,-3),[((-14,-13),(3,-17),(12,-12))],paper,None,3.4)
 shape(x,y,ang,(-17,9),[((-9,6),(-7,-2),(-2,-2)),((4,-3),(10,9),(17,9))],green,None,1.8)
 shape(x,y,ang,(0,9),[((-1,4),(-2,2),(-2,-2))],green,None,1.8)
rect(0,0,W,H,paper)
group('title')
T(50,53,'上海交通大学   /   生物统计方法',25,green,1)
T(1150,53,'Ⅲ期结肠癌随机试验   /   INT-0035',25,dim,1,'r')
line(50,77,1150,77,ink,2.2)
art(612,101,547)
T(44,192,'阳性淋巴结越多，',66,ink,1,limit=562)
T(44,280,'化疗获益越大吗？',66,green,1,limit=563)
T(50,345,'929 名Ⅲ期结肠癌患者随机分入观察组、',26,ink,0,limit=551)
T(50,390,'左旋咪唑组和左旋咪唑联合氟尿嘧啶组。',26,ink,0,limit=551)
T(50,435,'阳性淋巴结超过 4 枚者归入高受累组。',26,ink,0,limit=557)
end()
group('KM')
line(50,486,1150,486,grid,1.9)
T(50,548,'五年总生存率',39,ink,1)
T(338,546,'Kaplan–Meier',26,dim,1)
for pos,col,lab in [(735,obs,'观察'),(913,green,'联合治疗')]:
 line(pos,537,pos+48,537,col,5);dot(pos+24,537,6,col);T(pos+65,546,lab,26,col,1)
for i,x in enumerate([120,690]):
 k='node'+str(i)
 T(x-5,611,['低受累组','高受累组'][i],31,ink,1)
 T(x+145,609,'观察 '+str(int(yr.loc[(k,'Obs'),'n']))+' 人    联合 '+str(int(yr.loc[(k,'Lev+5FU'),'n']))+' 人',24,dim,0,limit=330)
 kmchart(x,658,i)
 T(x+177,945,'随访时间（年）',24,dim,0,'m')
 T(x-5,1006,'联合治疗获益',25,ink,1)
 T(x+173,1009,num(abs5.loc[k].diff_pp,True),42,green,1)
 T(x+302,1006,'个百分点',25,green,1)
line(600,584,600,1015,grid,1.8)
end()
group('contrast')
rect(0,1050,W,201,ink)
T(50,1107,'高受累组的五年生存率更低，两组的治疗获益差异未达统计学显著。',30,paper,1,limit=1110)
line(50,1135,1150,1135,'52717D',1.4)
T(51,1182,'获益差（高受累组减低受累组）',25,paper,1)
T(50,1227,'95% CI  −14.8 至 19.0 个百分点',24,paper,0)
T(447,1201,num(abs5.loc['high_minus_low'].diff_pp,True),58,'94E9D4',1)
T(582,1201,'个百分点',25,'94E9D4',1)
line(720,1159,720,1227,'64818C',1.4)
T(748,1181,'三组治疗与受累分组的交互检验',25,paper,1)
T(748,1226,'Cox 校正年龄和性别',24,paper,0)
T(1148,1226,'P = %.3f'%rd('interaction').iloc[0].p,30,'94E9D4',1,'r')
end()
group('four-node-threshold')
T(50,1322,'恰好 4 枚阳性淋巴结，归入哪一组？',38,ink,1)
T(1150,1321,'探索性分析',25,coral,1,'r')
for i,a in enumerate([-22,19,-25,24]):node(88+i*84,1396,a)
T(50,1474,'911 人有淋巴结计数，',25,dim,0)
T(50,1517,'其中 84 人恰好为 4 枚。',25,ink,1)
line(387,1361,387,1529,grid,1.8)
T(420,1383,'高受累界限',24,dim,1)
T(748,1383,'获益差（百分点）',24,dim,1,'m')
T(1150,1383,'95% 置信区间',24,dim,1,'r')
cv=lambda v:590+(v+15)*6.9
for t in [-10,0,10,20,30]:
 line(cv(t),1404,cv(t),1500,dim if t==0 else grid,2 if t==0 else 1.25)
 T(cv(t),1534,str(t).replace('-','−'),24,dim,0,'m')
for i,y in enumerate([1426,1484]):
 row=sensitivity.iloc[i+2]
 T(420,y+9,['超过 4 枚','至少 4 枚'][i],26,ink,1)
 CI(cv,y,row.delta_pp,row.lower,row.upper,green)
 T(1150,y+9,num(row.delta_pp,True)+'  ('+num(row.lower)+', '+num(row.upper)+')',25,ink,1,'r')
T(50,1592,'将这 84 人归入高受累组后，获益差增加 7.4 个百分点（配对 Bootstrap 95% CI  −3.8 至 18.5）。',25,ink,0,limit=1110)
end()
group('sources')
line(50,1625,1150,1625,ink,2)
T(50,1671,'Moertel 等，NEJM 1990',24,dim,1,link='https://doi.org/10.1056/NEJM199002083220602')
T(323,1671,'·   Ann Intern Med 1995',24,dim,1,link='https://pubmed.ncbi.nlm.nih.gov/7847642/')
T(1150,1671,'数据与代码    survival::colon   /   GitHub',24,green,1,'r',link=url)
end()
svg.append('</svg>')
out.with_suffix('.svg').write_text('\n'.join(svg),encoding='utf-8',newline='\n')
ET.parse(out.with_suffix('.svg'))
pdf.set_metadata({'title':'阳性淋巴结越多，化疗获益越大吗？','subject':'INT-0035 结肠癌辅助治疗与五年生存获益'})
pdf.save(out.with_suffix('.pdf'),garbage=4,deflate=True)
pdf.close()
with fitz.open(out.with_suffix('.pdf')) as z:
 page=z[0]
 print('Minimum text size',min(s['size'] for b in page.get_text('dict')['blocks'] for l in b.get('lines',[]) for s in l['spans']))
 page.get_pixmap(dpi=120).save(out.with_suffix('.png'))

temp.cleanup()
print('Poster files:',out.parent)
