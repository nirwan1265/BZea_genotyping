import random
random.seed(4)
W,Hh=1100,1690
# colour-blind-safe (Okabe-Ito): B73 sky blue, SEG orange, DONOR purple
B73="#56B4E9"; SEG="#E69F00"; DON="#5E3C99"; OK="#1B7837"; GRAY="#9AA3AD"; INK="#1F2933"; SOFT="#5B6670"
B73T="#1F78B4"  # darker blue for text on white
o=[]
def t(x,y,s,size=15,w="normal",fill=INK,anchor="start",style=""):
    o.append(f'<text x="{x}" y="{y}" font-size="{size}" font-weight="{w}" fill="{fill}" text-anchor="{anchor}" {style}>{s}</text>')
def rect(x,y,w,h,fill,rx=0,stroke="none",sw=0,extra=""):
    o.append(f'<rect x="{x}" y="{y}" width="{w}" height="{h}" rx="{rx}" fill="{fill}" stroke="{stroke}" stroke-width="{sw}" {extra}/>')
def line(x1,y1,x2,y2,c,w=2,extra=""):
    o.append(f'<line x1="{x1}" y1="{y1}" x2="{x2}" y2="{y2}" stroke="{c}" stroke-width="{w}" {extra}/>')
def circ(x,y,r,fill,stroke="none",sw=0): o.append(f'<circle cx="{x}" cy="{y}" r="{r}" fill="{fill}" stroke="{stroke}" stroke-width="{sw}"/>')
def panel(y,num,title,sub):
    circ(44,y+14,14,INK); t(44,y+19,str(num),14,"bold","#fff","middle")
    t(68,y+19,title,18,"bold"); t(68,y+40,sub,13.5,fill=SOFT)
def stick(x1,x2,y,c,ball_l=True,ball_r=True,w=4):
    line(x1,y,x2,y,c,w,'stroke-linecap="round"')
    if ball_l: circ(x1,y,4.5,c)
    if ball_r: circ(x2,y,4.5,c)
def check(x,y): o.append(f'<path d="M{x-6},{y} l4,5 l9,-10" fill="none" stroke="{OK}" stroke-width="3" stroke-linecap="round"/>')
def cross(x,y,c=DON): o.append(f'<path d="M{x-6},{y-6} l12,12 M{x+6},{y-6} l-12,12" stroke="{c}" stroke-width="3" stroke-linecap="round"/>')

o.append(f'<rect x="0" y="0" width="{W}" height="{Hh}" fill="#FFFFFF"/>')
t(W/2,38,"Calling introgressions with k-mers (no read mapping)",22,"bold",anchor="middle")
t(W/2,62,"one 100-kb window of the B73 genome · one sequenced sample = a pool of 6 BC2S3 plants from one plot",14,fill=SOFT,anchor="middle")

# ---------- panel 1: B73 list ----------
y=90; panel(y,1,"Make the B73 k-mer list (step 16)","Cut the B73 reference genome (RefGen v5) into every 31-letter word (k-mer). Keep only words that occur ONCE.")
gy=y+95
rect(80,gy-6,940,12,"#E6EAF0",6); t(70,gy+5,"B73",14,"bold",anchor="end")
rect(520,gy-6,190,12,"#C9CED6",6)
t(615,gy+30,"transposon / repeat",12.5,fill=SOFT,anchor="middle")
def row(xs,xe,c,klen=56,gap=14):
    for r_,off in enumerate([0,23,46]):
        x=xs+off
        while x+klen<=xe:
            stick(x,x+klen,gy-20-r_*11,c); x+=klen+gap
row(88,515,B73); row(525,705,GRAY,klen=44,gap=12); row(715,1020,B73)
stick(110,170,gy+58,B73); t(180,gy+63,"single-copy k-mer: kept (680 M of 817 M)",13.5)
stick(560,620,gy+58,GRAY); t(630,gy+63,"repeat k-mer: dropped (present in every genome)",13.5)

# ---------- panel 2: informative list per taxon ----------
y=290; panel(y,2,"Make each taxon's informative k-mer list (new_model/fix1, step 1)","Informative k-mers of a taxon = B73 single-copy k-mers found in NONE of that taxon's genome assemblies (PanAnd-1.0, from MaizeGDB).")
t(68,y+58,"Made once per taxon from the reference and the assemblies, before any sample is looked at. Example: parviglumis, assemblies TIL01 and TIL11.",13.5,fill=SOFT)
gy=y+100
rows=[("B73 k-mers",None),("parviglumis TIL01",{0,1,2,3,4,5,7,8,9}),("parviglumis TIL11",{0,1,2,3,4,5,7,8,9})]
for r_,(lab,has) in enumerate(rows):
    yy=gy+r_*32
    t(190,yy+5,lab,13,"bold" if has is None else "normal",fill=INK if has is None else SOFT,anchor="end")
    for i in range(10):
        x=202+i*36
        if has is None: stick(x,x+26,yy,DON if i==6 else GRAY)
        else: (check if i in has else cross)(x+13,yy)
t(580,gy+2,"Assemblies used:",13,"bold")
for k,s in enumerate(["diploperennis (Zd): Gigi, Momo","huehuetenangensis (Zh): RIMHU001","luxurians (Zl): RIL003","parviglumis (Zv): TIL01, TIL11","mexicana (Zx): TIL18, TIL25"]):
    t(580,gy+22+k*18,s,13,fill=SOFT)
stick(210,240,gy+118,GRAY); t(250,gy+123,"shared with the teosinte: found in every pool, whatever its state",13)
stick(210,240,gy+142,DON); t(250,gy+147,"informative: in no assembly of the taxon, so only B73 DNA carries it",13,"bold",fill=DON)

# ---------- panel 3: look up ----------
y=560; panel(y,3,"Look the k-mers up in each sample's reads (step 17; fix1 step 2)","KMC lists every 31-mer in the sample's raw reads. Each B73 k-mer (all, and the taxon's informative ones) is looked up in that list;")
t(68,y+58,"its position in B73 says which window it counts for (KCFtools). Reads are never mapped, so donor reads are not lost.",13.5,fill=SOFT)
by=y+150; t(80,by-62,"B73 region",14,"bold",fill=B73T)
rect(80,by-6,420,12,"#E6EAF0",6)
for i,(a,b) in enumerate([(90,230),(150,300),(260,410),(330,480),(110,250),(380,495)]):
    ry=by+22+(i%3)*12; line(a,ry,b,ry,"#7C8794",5,'stroke-linecap="round"')
for i in range(6):
    x=100+i*66; stick(x,x+52,by-22,B73); check(x+26,by-42)
t(290,by+80,"every B73 k-mer that a read covers is found",13.5,"bold",fill=OK,anchor="middle")
dx=560; t(dx,by-62,"donor (teosinte) region",14,"bold",fill=DON)
rect(dx,by-6,460,12,"#E6EAF0",6)
snps=[dx+164,dx+290,dx+420]
for i,(a,b) in enumerate([(dx+10,dx+150),(dx+80,dx+230),(dx+190,dx+340),(dx+260,dx+410),(dx+320,dx+455),(dx+40,dx+170)]):
    ry=by+22+(i%3)*12; line(a,ry,b,ry,"#B9AECF",5,'stroke-linecap="round"')
    for s in snps:
        if a<s<b: circ(s,ry,4,DON)
for s in snps: circ(s,by,5.5,DON)
for i in range(7):
    x=dx+10+i*64; a,b=x,x+52
    hit=any(a-2<=s<=b+2 for s in snps)
    stick(a,b,by-22,DON if hit else B73)
    (cross if hit else check)((a+b)/2,by-42)
t(dx+230,by+80,"k-mers that overlap a donor SNP or indel are missing",13.5,"bold",fill=DON,anchor="middle")
circ(dx+40,by+104,5,DON); t(dx+52,by+109,"teosinte SNP",12.5,fill=SOFT)
line(dx+170,by+104,dx+210,by+104,"#B9AECF",5,'stroke-linecap="round"'); t(dx+218,by+109,"read",12.5,fill=SOFT)

# ---------- panel 4: score ----------
y=850; panel(y,4,"Score the window (step 20)","r = k-mers found in the pool ÷ k-mers our sequenced B73 control samples find at the same depth. Expected DONOR level d: from the teosinte")
t(68,y+58,"assemblies to start with, then learned from all our pools of the taxon (our donor plants are not the assembly plants).",13.5,fill=SOFT)
base=y+215; x0=170; h=130
line(x0-20,base,x0+560,base,SOFT,1.5)
line(x0-20,base-h,x0+560,base-h,SOFT,1,'stroke-dasharray="5,5"'); t(x0-28,base-h+5,"1.0",13,fill=SOFT,anchor="end"); t(x0-28,base+5,"0",13,fill=SOFT,anchor="end")
for i,(lab,val,c,tc,desc) in enumerate([("B73",1.0,B73,B73T,"all plants AA"),("SEG",0.66,SEG,"#B07800","about half B73, half donor"),("DONOR",0.27,DON,DON,"all plants BB (Zd)")]):
    x=x0+30+i*180; rect(x,base-h*val,90,h*val,c,4)
    t(x+45,base-h*val-10,f"r ≈ {val:.2f}" if val!=1.0 else "r ≈ 1",14,"bold",anchor="middle")
    t(x+45,base+22,lab,15,"bold",fill=tc,anchor="middle"); t(x+45,base+40,desc,12,fill=SOFT,anchor="middle")
ex=[("Average window, typical Zd pool:",INK,"bold"),
    ("B73 reference: ~32,000 single-copy k-mers.",INK,"normal"),
    ("Our sequenced B73 controls find ~30% at",INK,"normal"),
    ("this depth: ~9,600 = the expected count.",INK,"normal"),
    ("DONOR: the Zd assemblies have only 27% of",DON,"normal"),
    ("these k-mers, so the pool finds ~2,600:",DON,"normal"),
    ("r = 2,600 / 9,600 = 0.27.",DON,"bold"),
    ("SEG: shared k-mers (27%) are found as usual;",INK,"normal"),
    ("the rest come only from the B73 half,",INK,"normal"),
    ("found 0.54 as often: 0.27 + 0.73 × 0.54 = 0.66.",INK,"bold")]
for k,(txt,c,wt) in enumerate(ex): t(x0+605,base-140+k*18,txt,13,wt,fill=c)

# ---------- panel 5: where to use the informative counts ----------
y=1140; panel(y,5,"Where the teosinte keeps most B73 k-mers, score with the informative k-mers (fix1 step 3)","Example: parviglumis chr7 54-65 Mb, where parviglumis keeps ~90% of B73's k-mers. The shared 90% are found in every pool, whatever its")
t(68,y+58,"state, so with all k-mers SEG and DONOR score almost alike (left). With only the informative k-mers they separate (right).",13.5,fill=SOFT)
def bars(x0,base,h,vals,title,contrast,good):
    t(x0+105,base-h-26,title,13.5,"bold",anchor="middle")
    line(x0-6,base,x0+215,base,SOFT,1.2); line(x0-6,base-h,x0+215,base-h,SOFT,1,'stroke-dasharray="4,4"')
    for i,(lab,v,c,tc) in enumerate(zip(["B73","SEG","DONOR"],vals,[B73,SEG,DON],[B73T,"#B07800",DON])):
        x=x0+8+i*70; rect(x,base-h*v,46,h*v,c,3)
        t(x+23,base-h*v-6,f"{v:.2f}",12,"bold",anchor="middle"); t(x+23,base+16,lab,12,"bold",fill=tc,anchor="middle")
    t(x0+105,base+38,contrast,13,"bold",fill=OK if good else DON,anchor="middle")
bb=y+200
bars(180,bb,90,[1.0,0.95,0.90],"parviglumis pools, all B73 k-mers","contrast 0.5",False)
bars(560,bb,90,[1.0,0.70,0.35],"same pools, informative k-mers only","contrast 3.2",True)
t(830,bb-70,"Per taxon and window, the",13,fill=SOFT); t(830,bb-52,"informative counts are used if",13,fill=SOFT)
t(830,bb-34,"B73 has ≥ 200 of them there and",13,fill=SOFT); t(830,bb-16,"the SEG-DONOR contrast rises",13,fill=SOFT)
t(830,bb+2,"≥ 1.2× (33-53% of measured",13,fill=SOFT); t(830,bb+20,"windows, by taxon).",13,fill=SOFT)
t(68,bb+64,"Contrast = the SEG-DONOR gap in noise units; bar heights illustrative. In those windows the DONOR level comes from our pools called DONOR there.",13,fill=SOFT)

# ---------- panel 6: HMM ----------
y=1440; panel(y,6,"HMM along each chromosome (steps 20-21)","Windows → B73 / SEG / DONOR. Switches follow the NAM genetic map; switch rate ρ fitted by maximum likelihood.")
px0,px1,pyb,ph=110,1040,y+160,90
line(px0,pyb,px1,pyb,SOFT,1); line(px0,pyb-ph,px1,pyb-ph,SOFT,1,'stroke-dasharray="4,4"')
t(px0-8,pyb-ph+5,"1.0",12,fill=SOFT,anchor="end"); t(px0-8,pyb+5,"0",12,fill=SOFT,anchor="end"); t(px0-40,pyb-ph/2,"r",15,"bold",fill=SOFT)
n=150; states=[]
for i in range(n):
    s=0
    if 40<=i<70: s=1
    if 95<=i<125: s=2
    states.append(s)
lv={0:1.0,1:0.62,2:0.22}
for i,s in enumerate(states):
    v=max(0.02,min(1.25,lv[s]+random.gauss(0,0.09)))
    x=px0+(px1-px0)*i/(n-1); circ(x,pyb-ph*v,2.6,{0:B73,1:SEG,2:DON}[s])
sy=pyb+16; i=0
while i<n:
    j=i
    while j<n and states[j]==states[i]: j+=1
    xa=px0+(px1-px0)*i/(n-1); xb=px0+(px1-px0)*(j-1)/(n-1)
    rect(xa,sy,max(4,xb-xa+6),20,{0:B73,1:SEG,2:DON}[states[i]])
    i=j
t(px0,sy+42,"called states",12.5,fill=SOFT)
for k,(lab,c) in enumerate([("B73 (all plants AA)",B73),("SEG (plants AA, AB or BB)",SEG),("DONOR (all plants BB)",DON)]):
    rect(px0+200+k*240,sy+31,14,14,c,3); t(px0+220+k*240,sy+43,lab,13)
svg=f'<svg xmlns="http://www.w3.org/2000/svg" width="{W}" height="{Hh}" viewBox="0 0 {W} {Hh}" font-family="Helvetica, Arial, sans-serif">'+"".join(o)+"</svg>"
open(__import__("os").path.join(__import__("os").path.dirname(__import__("os").path.abspath(__file__)), "kmer_method.svg"),"w").write(svg)
print("ok")
