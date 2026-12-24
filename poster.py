import fitz,os,re,pandas as pd,numpy as np
from tempfile import TemporaryDirectory
from fontTools.ttLib import TTFont
from fontTools import subset
from pathlib import Path
os.chdir(Path(__file__).resolve().parent)
tmp=TemporaryDirectory()
# This is a fixed-layout publication for the archived results.
# Stop instead of silently mixing revised inputs and printed annotations.
from subprocess import run
import sys
run([sys.executable,"verify.py"],check=True)
W=1200;H=1699
ink='132E40';muted='435E6B';teal='00756B';gold='B44D22';light='D3DFE1';mint='E4F3EF';white='FFFFFF';blue='256292';gray='798B94'
def col(h):return tuple(int(h[i:i+2],16)/255 for i in (0,2,4))
def start(mm):
 global doc,p,scale
 scale=mm*72/25.4/W
 doc=fitz.open();p=doc.new_page(width=W*scale,height=H*scale)
 for k in fonts:p.insert_font(fontname=k,fontfile=fonts[k])
def end(path):
 doc.save(path,garbage=4,deflate=True)
 doc.close()
def T(x,y,t,s=19,c=ink,b=0,align='l',mx=None):
 en=not re.search('[^\x00-\x7F–−Δ≥≤×]',t)
 k=('en' if en else 'cn')+str(b)
 f=F[k];w=f.text_length(t,fontsize=s)
 if mx and w>mx:s=s*mx/w;w=mx
 if align=='r':x-=w
 if align=='m':x-=w/2
 if x<0 or x+w>W:print('overflow',t,x,w)
 p.insert_text((x*scale,y*scale),t,fontsize=s*scale,fontname=k,color=col(c))
def line(x,y,u,v,c=light,l=1.4):
 p.draw_line((x*scale,y*scale),(u*scale,v*scale),width=l*scale,color=col(c))
def rect(x,y,w,h,c):p.draw_rect(fitz.Rect(x*scale,y*scale,(x+w)*scale,(y+h)*scale),color=None,fill=col(c))
def dot(x,y,r,c):p.draw_circle((x*scale,y*scale),r*scale,color=col(white),fill=col(c),width=1.1*scale)
def bar(x,y,l,h,v,c,r=6):
 line(x(l),y,x(h),y,c,3.5);line(x(l),y-5,x(l),y+5,c,1.8);line(x(h),y-5,x(h),y+5,c,1.8);dot(x(v),y,r,c)
def head(y,n,t):
 T(50,y,n,23,teal,1);T(101,y,t,28,ink,1)
fonts={}
for i,wt in enumerate(['Regular','Bold']):
 f=TTFont('/usr/share/fonts/opentype/noto/NotoSansCJK-'+wt+'.ttc',fontNumber=2)
 ss=subset.Subsetter(options=subset.Options(retain_gids=True))
 ss.populate(text=Path(__file__).read_text()+''.join(chr(i) for i in range(32,127)))
 ss.subset(f);k='cn'+str(i);fonts[k]=str(Path(tmp.name)/(k+'.otf'));f.save(fonts[k])
 fonts['en'+str(i)]='/usr/share/fonts/truetype/dejavu/DejaVuSans'+('-Bold' if i else '')+'.ttf'
F={k:fitz.Font(fontfile=v) for k,v in fonts.items()}
start(594)
rect(0,0,W,11,teal)
T(50,55,'BIO3502    /    生物统计方法     ·     上海交通大学',19,teal,1)
T(1150,55,'Ⅲ期结肠癌随机试验再分析     /     INT-0035',18,muted,1,'r')
T(48,131,'阳性淋巴结越多，辅助治疗获益越大吗？',53,ink,1)
T(50,186,'高受累组预后较差，但两组的五年生存获益差异仍不确定。',30,teal,1)
line(50,222,1150,222,ink,2)
T(50,265,'研究缘起',22,ink,1)
T(191,265,'1990 年的探索性分析提示，阳性淋巴结超过 4 枚的患者可能获益更多。我们用同一试验',21)
T(191,299,'较长随访的公开数据，检验这一信号，并考察恰好 4 枚时的归组方式对估计的影响。',21)
T(50,350,'数据与方法',22,ink,1)
T(191,350,'929 人随机分入观察、左旋咪唑单药和左旋咪唑联合氟尿嘧啶三组。452 人死亡，477 人右删失。',20,ink,0,'l',960)
T(191,383,'用 Kaplan–Meier 法估计五年总生存率，用调整年龄、性别的 Cox 模型检验治疗与分组的交互。',20,ink,0,'l',960)
line(50,420,1150,420)
head(466,'01','联合治疗比观察提高了多少五年总生存率？')
T(50,511,'原表高组为 >4 枚',19,muted,1)
T(296,511,'五年总生存率',19,muted,1)
T(660,511,'联合减观察（百分点，95% CI）',19,muted,1)
for j,(t,l,h,v,a,b) in enumerate([('低受累组',1.101,18.470,9.786,61.249,71.0345),('高受累组',-2.632,26.406,11.887,29.885,41.772)]):
 y=569+j*81
 T(50,y,t,23,ink,1)
 T(51,y+28,['观察 228 人，联合 225 人','观察 87 人，联合 79 人'][j],16,muted)
 xx=lambda z:286+z*4.45
 line(xx(0),y-5,xx(75),y-5,light,1.4)
 line(xx(a),y-5,xx(b),y-5,teal,3)
 dot(xx(a),y-5,7,gray);dot(xx(b),y-5,7,teal)
 T(xx(a)-14,y+2,f'{a:.1f}%',18,muted,1,'r');T(xx(b)+14,y+2,f'{b:.1f}%',18,teal,1)
 x=lambda z:675+(z+10)*6.2
 bar(x,y-6,l,h,v,teal)
 T(950,y+1,f'+{v:.1f}  ({l:.1f}, {h:.1f})'.replace('-','−'),18,ink,1)
for v in (-10,0,10,20,30):
 if v==0:line(x(v),531,x(v),678,gray,1.5)
 T(x(v),706,str(v).replace('-','−'),16,muted,0,'m')
dot(338,701,6,gray);T(354,707,'观察',17,muted)
dot(449,701,6,teal);T(465,707,'联合治疗',17,teal)
rect(50,738,1100,133,mint)
T(73,782,'高受累组获益减去低受累组获益',22,ink,1)
T(73,840,'+2.1',43,teal,1);T(195,839,'个百分点',21,teal,1)
T(358,837,'95% CI  −14.8 至 +19.0',20,ink,1)
line(635,761,635,849,'ACD4C8',1.6)
T(662,779,'区间跨过零，且两个方向都留有较大余地。',21,ink,1,'l',463)
T(662,816,'现有样本无法确定哪一组获益更多，',20)
T(662,846,'也不能证明两组获益相同。',20)
head(936,'02','恰好 4 枚阳性淋巴结，归入哪一组？')
T(50,977,'在有计数的 911 人中，84 人恰好为 4 枚。改变阈值后，观察组 37 人、联合组 23 人和单药组 24 人换组。',20,muted,0,'l',1100)
T(50,1032,'高受累组定义',18,muted,1)
T(430,1032,'两组五年获益之差（高减低，百分点）',18,muted,1,'m')
T(697,1032,'估计值（95% CI）',18,muted,1)
x2=lambda v:275+(v+20)*7.4
for v in (-20,-10,0,10,20,30):
 line(x2(v),1052,x2(v),1185,gray if v==0 else light,1.5 if v==0 else .8)
 T(x2(v),1213,str(v).replace('-','−'),16,muted,0,'m')
for i,(l,h,v,t) in enumerate([(-11.33,23.46,6.068,'超过 4 枚'),(-2.60,29.611,13.506,'至少 4 枚')]):
 y=1082+i*74
 T(50,y+6,t,22,ink,1);bar(x2,y,l,h,v,blue,7)
 T(685,y+6,f'+{v:.1f}  ({l:.1f}, {h:.1f})'.replace('-','−'),18,blue,1)
line(905,1014,905,1216)
T(930,1046,'改变阈值后的变化',20,muted,1)
T(930,1106,'+7.4',36,gold,1);T(1036,1106,'个百分点',19,gold,1)
T(930,1146,'95% CI  −3.8 至 +18.5',18,ink,1,'l',218)
T(930,1182,'点估计随分组方式变化，',17,muted)
T(930,1209,'变化幅度仍不确定。',17,muted)
T(50,1260,'两种阈值使用同一批患者，均按原始计数重分。在联合与观察臂内重抽患者 10,000 次，每次同步计算两个阈值下的获益差。',17,muted,0,'l',1100)
line(50,1294,1150,1294)
head(1343,'03','相对效应也未显示明确的组间差异')
T(50,1394,'联合治疗相对观察的死亡风险比',20,muted,1)
T(50,1435,'低受累组',20);T(186,1435,'0.66  (0.49–0.89)',21,ink,1)
T(50,1475,'高受累组',20);T(186,1475,'0.72  (0.50–1.04)',21,ink,1)
line(464,1370,464,1490)
T(493,1394,'高组 HR / 低组 HR 为 1.10（95% CI 0.68–1.77），P = 0.703。',20,ink,1,'l',655)
T(493,1435,'三臂总体交互检验 P = 0.891。允许两组基线风险',20)
T(493,1475,'随时间各自变化后，三臂交互检验 P = 0.850。',20)
rect(0,1518,W,181,'F0F4F5')
T(50,1557,'解释边界',18,ink,1)
T(159,1557,'原表有 18 人缺计数，12 人分组与计数不符。阈值比较属于事后探索，不能据此选定最佳切点。',18,muted,0,'l',987)
T(159,1589,'本研究复核历史试验的亚组信号，未使用独立队列，结论不直接用于当前选药。',18,muted)
T(50,1630,'来源',17,ink,1)
T(159,1630,'Moertel et al. NEJM 1990, 322:352–358  /  Ann Intern Med 1995, 122:321–326  /  survival::colon  /  NCI PDQ',16,muted,0,'l',990)
T(50,1670,'BIO3502     /     生物统计方法',16,teal,1)
T(1150,1670,'公开数据二次分析',16,muted,0,'r')
end('docs/poster.pdf')
tmp.cleanup()
