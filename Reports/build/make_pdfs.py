import os
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.lib.colors import HexColor as X, white
from reportlab.lib.styles import ParagraphStyle as PS
from reportlab.lib.pagesizes import A4
from reportlab.lib.utils import ImageReader
from reportlab.pdfgen.canvas import Canvas
from reportlab.platypus import *
STUDENT = ""      # <- write your name / student number here, then rerun
H=os.path.dirname(os.path.abspath(__file__)); F=H+"/fig/"; OUT=H+"/../"
A3D=H+"/../../OpenMC_LYSO_Kod_Sunumu/assets/omc3b_24.png"
for n,w in (("L","Regular"),("LB","Bold"),("LI","Italic")): pdfmetrics.registerFont(TTFont(n,f"/usr/share/fonts/truetype/lato/Lato-{w}.ttf"))
pdfmetrics.registerFontFamily("L",normal="L",bold="LB",italic="LI",boldItalic="LB")
INK,MUT,BL,LN=X("#191919"),X("#5a5a5a"),X("#1757ac"),X("#d9dee5")
def table(rows,widths,fs,pad=5,num=False):
    b=PS("c",fontName="L",fontSize=fs,leading=fs*1.25,textColor=INK); h=PS("h",parent=b,fontName="LB",textColor=BL)
    br,hr=PS("r",parent=b,alignment=2),PS("hr",parent=h,alignment=2)
    t=Table([[Paragraph(c,(hr if i==0 else br) if num and j else (h if i==0 else b)) for j,c in enumerate(r)] for i,r in enumerate(rows)],colWidths=widths,hAlign="LEFT",repeatRows=1)
    t.setStyle([("LINEBELOW",(0,0),(-1,0),1.2,BL),("LINEBELOW",(0,1),(-1,-1),.5,LN),("VALIGN",(0,0),(-1,-1),"MIDDLE"),("LEFTPADDING",(0,0),(0,-1),0),("TOPPADDING",(0,0),(-1,-1),pad),("BOTTOMPADDING",(0,0),(-1,-1),pad)])
    return t
# ================= 1) PLAN =================
b=PS("b",fontName="L",fontSize=10.3,leading=14.2,textColor=INK,spaceAfter=5)
h=PS("h",fontName="LB",fontSize=13,leading=17,textColor=BL,spaceBefore=9,spaceAfter=4,keepWithNext=1)
T=PS("T",fontName="LB",fontSize=19,leading=24,textColor=INK,spaceAfter=3)
sub=PS("s",parent=b,textColor=MUT,spaceAfter=8)
bl=PS("bl",parent=b,leftIndent=13,bulletIndent=2,spaceAfter=3)
P=Paragraph; U=lambda s:P(s,bl,bulletText="•")
S=[P("Energy Deposition of Gamma Rays in a LYSO Scintillator Array",T),
 P("Preliminary MC Modeling Plan · Monte Carlo Methods project, Step 2"+(" · "+STUDENT if STUDENT else ""),sub),
 P("<b>Objective.</b> I will use OpenMC in fixed-source photon transport mode to study how 511 keV gamma rays deposit energy in a pixelated LYSO detector, and how the source geometry affects the spatial distribution. As a second part, I will calculate ideal energy spectra for Na-22 and Cs-137 gammas.",b),
 P("1. Geometry",h),
 U("<b>Detector (main model):</b> 24 × 24 array of LYSO crystals (576 cells). Each crystal is 1.8 × 1.8 × 6 mm³, giving a total area of 43.2 × 43.2 mm². The crystals are in direct contact, with no reflector or air gaps."),
 U("<b>Material:</b> LYSO, 7.1 g/cm³ (approx. 71.4% Lu, 4.0% Y, 6.4% Si, 18.2% O by weight; Ce doping neglected)."),
 U("<b>Surroundings:</b> 20 × 20 × 20 cm³ void region with vacuum outer boundaries. There is no shielding, collimator or phantom."),
 U("<b>Edge-effect check:</b> a 28 × 28 array, which adds a two-crystal guard ring around the main array."),
 U("<b>Spectrum model:</b> 8 × 8 LYSO array with 2.8 × 2.8 × 21 mm³ crystals at 3 mm pitch, based on an existing Geant4 setup."),
 Image(F+"sources.png",width=430,height=430*ImageReader(F+"sources.png").getSize()[1]/ImageReader(F+"sources.png").getSize()[0]),
 P("Side view of the two source configurations for the main model.",PS("cap",parent=sub,alignment=1,fontSize=9)),
 P("2. Source definition",h),P("All sources emit photons.",b),
 table([["Source","Energy","Geometry"],["Uniform flood","511 keV","43.2 × 43.2 mm² plane at z = −5 cm, parallel beam along +z"],["Point","511 keV","On the array axis at z = −5 cm, isotropic"],["Na-22 (spectrum model)","511 and 1275 keV, equal intensity","Point source, 15° half-angle cone toward the array"],["Cs-137 (spectrum model)","662 keV","Same as Na-22"]],[125,130,240],9.8,4),
 Spacer(1,7),P("The sources are simplified: the full decay scheme and the coincident emission of annihilation photons are not modeled. I plan to run about 1 million histories per case, and up to 10 million for the point source because fewer of its photons reach the detector.",b),
 P("3. Tallies",h),
 U("<b>Energy deposition</b> (<i>heating</i> with a cell filter): average energy deposited in each of the 576 crystals, in eV per source particle."),
 U("<b>Pulse height</b> (<i>pulse-height</i> with cell and energy filters): distribution of the total energy deposited in the 8 × 8 array per source photon, in 1 keV bins."),
 P("Statistical uncertainties will be checked by increasing the number of histories and by using independent random seeds.",b),
 P("4. Expected outputs",h),
 U("<b>2D energy deposition and relative uncertainty maps</b> of the 24 × 24 array. I expect a nearly uniform map for the flood source, with a small decrease at the edges, where less scattered radiation arrives from neighboring crystals. For the point source, I expect a maximum at the center and a gradual decrease toward the corners."),
 U("<b>Radial profiles</b> comparing the two sources and testing the edge effect with the guard ring."),
 U("<b>Energy spectra</b> with full-energy peaks at 511 and 1275 keV (Na-22) and 662 keV (Cs-137), and Compton edges near 341, 1062 and 478 keV, respectively. These will be compared with Geant4 results."),
 U("<b>Convergence:</b> statistical uncertainty should decrease approximately as 1/√N, where N is the number of histories."),
 P("Limitations",h),
 P("Optical photon transport, SiPM response and electronic noise are not included. The spectra will therefore represent ideal energy deposition, without realistic detector resolution.",b)]
SimpleDocTemplate(OUT+"1_Preliminary_MC_Modeling_Plan.pdf",pagesize=A4,leftMargin=50,rightMargin=50,topMargin=46,bottomMargin=44,title="Preliminary MC Modeling Plan",author=STUDENT).build(S)
# ================= 2) SLIDES =================
W,HH=960,540; M=48
c=Canvas(OUT+"2_Final_Presentation.pdf",pagesize=(W,HH)); c.setTitle("Energy Deposition in a LYSO Array with OpenMC"); c.setAuthor(STUDENT)
n=[0]
def para(s,x,top,w,fs=19,col=INK,lead=1.32,font="L"):
    p=Paragraph(s,PS("p",fontName=font,fontSize=fs,leading=fs*lead,textColor=col)); _,ht=p.wrap(w,900); p.drawOn(c,x,top-ht); return top-ht
def slide(t):
    if n[0]: c.showPage()
    n[0]+=1; para(t,M,HH-32,W-2*M,28,INK,1.15,"LB")
    c.setFont("L",11);c.setFillColor(MUT);c.drawRightString(W-M,20,str(n[0]))
def buls(items,x,top,w,fs=19,gap=11):
    for s in items:
        c.setFillColor(BL);c.circle(x+4,top-fs*.72,3,stroke=0,fill=1); top=para(s,x+18,top,w-18,fs)-gap
    return top
def img(p,x,top,w=None,h=None):
    iw,ih=ImageReader(p).getSize(); s=min((w or 9e9)/iw,(h or 9e9)/ih); c.drawImage(p,x+((w-iw*s)/2 if w else 0),top-ih*s,iw*s,ih*s,mask="auto"); return top-ih*s
def tab(rows,widths,x,top,fs=16,num=False,pad=6):
    t=table(rows,widths,fs,pad,num); _,ht=t.wrap(sum(widths),900); t.drawOn(c,x,top-ht); return top-ht
# 1
n[0]=1
para("Gamma-ray energy deposition in a LYSO scintillator array",M,400,500,38,INK,1.15,"LB")
para("An OpenMC Monte Carlo study",M,250,480,21,MUT)
para("Monte Carlo Methods · Final project<br/>December 28, 2026"+("<br/>"+STUDENT if STUDENT else ""),M,120,480,16,MUT)
img(A3D,560,400,360)
# 2
slide("Where do gamma rays deposit energy in a LYSO array?")
buls(["LYSO is a dense, high-Z scintillator widely used to detect the 511 keV annihilation photons in PET.",
 "Before studying light and electronics, we need to know where the gamma energy is deposited."],M,435,W-2*M)
para("Objectives",M,300,400,21,BL,1.2,"LB")
buls(["Map the energy deposited in each of 576 crystals for a parallel flood source and a point source.",
 "Find out why crystals at the edge of the array receive less energy.",
 "Calculate Na-22 and Cs-137 energy spectra, and compare Na-22 with an existing Geant4 simulation."],M,264,W-2*M)
# 3
slide("Model: 576 LYSO crystals in a void, with vacuum boundaries")
y=img(A3D,M,440,390); para("24 × 24 array, 43.2 × 43.2 × 6 mm³",M+80,y-12,340,14,MUT)
tab([["","Main model","Spectrum model"],["Array","24 × 24","8 × 8"],["Crystal","1.8 × 1.8 × 6 mm³","2.8 × 2.8 × 21 mm³"],["Pitch","1.8 mm (no gaps)","3 mm (0.2 mm gaps)"],["Purpose","Energy maps","Energy spectra"]],[75,165,175],490,440)
buls(["LYSO: 7.1 g/cm³, nominal composition (71% Lu, 4% Y, 6–7% Si, 18% O by weight)","Variant: 28 × 28 array, adding a two-crystal guard ring"],490,235,420,17)
# 4
slide("Two sources for the maps, and two tallies for two questions")
img(F+"sources.png",M,452,W-2*M,222)
tab([["Tally","What it gives","Used for"],["<b>heating</b> + cell filter","Mean energy deposited per crystal (eV per source photon)","24 × 24 maps, 511 keV"],["<b>pulse-height</b> + cell and energy filters","Distribution of energy deposited per photon (1 keV bins)","Na-22 and Cs-137 spectra"]],[245,430,189],M,220,15)
para("Fixed-source photon transport · 1 million histories per run (10 million for the main point-source run). Spectrum runs use a point source with a 15° cone aimed at the array.",M,76,W-2*M,14,MUT)
# 5
slide("Flood map is nearly uniform; point source peaks at center")
img(F+"maps.png",M,455,W-2*M,335)
para("Mean per crystal: 240.4 eV per source photon (flood) and 11.5 eV (point). These cannot be compared as efficiencies: most photons from the isotropic source never reach the array.",M,102,W-2*M,16)
# 6
slide("Energy falls toward the edge: 5% for flood, 21% for point")
img(F+"radial.png",M-8,450,510)
buls(["<b>Point source:</b> outer crystals are farther away and see the source at an angle, so fewer photons reach them.",
 "<b>Flood source:</b> flat out to about 20 mm, then a drop of about 6% in the outermost crystals.",
 "The beam is uniform, so why is there an edge drop?"],575,430,340,18.5,14)
para("Difference = mean for r &lt; 10 mm minus mean for r ≥ 20 mm, in percentage points of the array mean. Error bars: ±1σ. Flood: mean of two seeds.",M,68,W-2*M,13,MUT)
# 7
slide("The edge drop comes from the edge of the beam, not of the array")
img(F+"guard.png",M-8,450,500)
tab([["Case","Edge / mean","Center − edge"],["24 × 24 array","0.940","5.2 ± 0.4"],["Guard ring, same beam","0.942","5.1 ± 0.4"],["Guard ring, wider beam","0.989","0.9 ± 0.4"]],[165,85,100],565,438,15,True)
buls(["Adding crystals alone changes almost nothing.","Lighting them too raises edge crystals by about 7% at equal fluence.",
 "Edge crystals lack scattered photons from lit neighbors."],565,290,350,18,10)
para("Center − edge in percentage points, defined as on the previous slide. Edge = outermost ring of the central 24 × 24 crystals. Means of two seeds, ±1σ.",M,68,W-2*M,13,MUT)
# 8
slide("Spectra show the expected full-energy peaks and Compton edges")
y=img(F+"spectra.png",M,452,W-2*M,320)
buls(["The small peaks about 54 keV below the full-energy peaks come from lutetium K X-rays escaping the crystals.",
 "Lines are sharp because OpenMC gives deposited energy only, with no detector resolution."],M,y-10,W-2*M,17,6)
# 9
slide("OpenMC and Geant4 agree within about 3% for Na-22")
img(F+"g4.png",M-8,450,500)
tab([["Counts","OpenMC","Geant4","Ratio"],["All events","172,549","174,748","0.987"],["511 keV peak","71,238","72,350","0.985"],["1275 keV peak","24,609","23,818","1.033"]],[120,80,80,65],565,438,15,True)
buls(["Same crystal array, source and 1 million photons in both.","The OpenMC broadening (σ = 28.6 keV at 511 keV) was taken from Geant4, so matching peak widths are not a validation.",
 "The 1275 keV peak is shifted in Geant4, probably because its scale is calibrated only at 511 keV."],565,288,350,16.5,9)
para("Peak windows: 460–560 keV and 1180–1370 keV.",M,68,W-2*M,13,MUT)
# 10
slide("Statistics are under control; optics are not modeled")
para("Statistics",M,440,400,21,BL,1.2,"LB")
tab([["Run","Histories","Mean rel. σ per crystal"],["Flood","100 thousand","12.2%"],["Flood","1 million","4.0%"],["Point","1 million","18.5%"],["Point","10 million","5.8%"]],[70,125,195],M,405,15,True)
buls(["σ falls as 1/√N, as expected.","Two seeds agree: χ²/dof = 1.01, totals within 0.1%.","The flood map varies by 4.9%, but mostly from noise: about 2.9% remains after removing it."],M,238,400,17,8)
para("Limitations",510,440,400,21,BL,1.2,"LB")
buls(["No optical photons, reflector, SiPM or electronic noise.","Nominal LYSO composition, not manufacturer data.","Lu-176 background is not included.","Photons are emitted one at a time; real Na-22 emits them in coincidence.","No comparison with measured data yet."],510,405,402,18,11)
# 11
slide("Conclusion: the objectives were achieved")
buls(["<b>Source geometry controls the map.</b> A parallel beam gives nearly uniform deposition; a point source gives a center-to-edge difference of about 21 percentage points.",
 "<b>The 6% edge drop is a beam-edge effect.</b> It mostly disappears when the neighboring crystals are also illuminated.",
 "<b>The gamma transport is consistent with Geant4.</b> Na-22 counts agree within 1.3% overall and about 3% in the peaks."],M,430,W-2*M,21,16)
para("What I learned",M,215,400,21,BL,1.2,"LB")
buls(["Choose the tally for the question: <b>heating</b> gives an average, <b>pulse-height</b> gives a spectrum.",
 "Runs with the same random seed are not independent, so they cannot be used to test statistical agreement."],M,180,W-2*M,19,10)
c.save()
