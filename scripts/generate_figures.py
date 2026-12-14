from pathlib import Path
from html import escape
base=Path(__file__).resolve().parents[1]/"assets"
base.mkdir(exist_ok=True)
navy="#10283E"
gold="#F3C368"
teal="#61D0BF"
def label(x,y,s,size,color="white",anchor="start"):
    return f'<text x="{x}" y="{y}" fill="{color}" text-anchor="{anchor}" font-size="{size}" font-family="Arial,sans-serif">{escape(s)}</text>'
def rect(x,y,w,h,c):
    return f'<rect x="{x}" y="{y}" width="{w}" height="{h}" fill="{c}"/>'
def save(name,h,title,body):
    data=f'<svg xmlns="http://www.w3.org/2000/svg" width="960" height="{h}" viewBox="0 0 960 {h}"><title>{escape(title)}</title>{rect(0,0,960,h,navy)}{body}</svg>'
    (base/(name+".svg")).write_bytes((data+'\n').encode())
s=label(40,45,"ERDŐS   /   142                                           RESEARCH MANUSCRIPT     •     DEC 2026",17,teal)
s+=label(38,108,"Progression-free sets",50)+label(40,150,"in intervals and finite groups",26,gold)
for i in range(27):
    if "2" not in [str(i//9),str(i//3%3),str(i%3)]:
        s+=rect(41+33*i,184,20,8,teal)
    else:
        s+=rect(41+33*i,187,20,2,"#668397")
save("banner",218,"The highlighted integers have ternary digits zero or one",s)
s=label(40,41,"Logarithmic density loss   •   exponent bounds for three terms",24)
s+=rect(60,105,840,3,"#78919F")+rect(396,102,504,9,teal)
for x,t in [(60,"0"),(340,"1/6"),(396,"1/5"),(900,"1/2")]:
    s+=rect(x-2,96,4,20,gold)+label(x,83,t,19,gold,"middle")
s+=label(332,146,"Cited benchmark",17,"white","end")+label(394,146,"Proposed lower exponent",17,teal)+label(907,146,"Construction",17,"white","end")
s+=label(40,188,"The highlighted range concerns log log (N / r₃(N)) divided by log log N. A limit need not exist.",17)
save("bounds",213,"Proposed lower and upper limits for the exponent",s)
s=label(40,41,"Two half-open intervals   •   31 of 48 equal cells",24)
for i in range(48):
    s+=rect(48+18*i,71,16,25,teal if i<16 else gold if 28<=i<43 else "#3D5366")
for i in [0,16,24,28,43,48]:
    s+=label(48+18*i,124,str(i),17,"white","middle")
s+=label(48,161,"[0, 16/48)",18,teal)+label(552,161,"[28/48, 43/48)",18,gold)
save("support",189,"Support of the seven- and eight-term construction",s)
