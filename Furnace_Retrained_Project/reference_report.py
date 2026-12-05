"""Build the research report from the exported CSVs. Requires PyMuPDF."""
import csv
from pathlib import Path
import textwrap
import fitz

ROOT = Path(__file__).resolve().parent
OUT = ROOT/"retrained"
def rows(name):
    with (OUT/name).open(encoding="utf-8-sig",newline="") as f:
        return list(csv.DictReader(f))

doc = fitz.open()
ink=(.11,.17,.21)
teal=(.02,.39,.40)
muted=(.31,.39,.44)
pale=(.90,.95,.94)
rust=(.69,.31,.17)
fonts={}
for key,filename,fallback in [("R","segoeui.ttf","helv"),("B","segoeuib.ttf","hebo"),("T","georgia.ttf","tiro")]:
    path=Path("C:/Windows/Fonts")/filename
    fonts[key]=(fitz.Font(fontfile=str(path)) if path.exists() else fitz.Font(fontname=fallback))
toc=[]
def txt(x,y,text,size=10,font="R",color=ink):
    page.insert_text((x,y),str(text),fontname=font,fontsize=size,color=color)
def line(x,y,x2,y2,color=pale,width=.8):
    page.draw_line((x,y),(x2,y2),color=color,width=width)
def wrap(value,width,size=10,font="R"):
    lines=[]
    for word in str(value).split():
        if lines and fonts[font].text_length(lines[-1]+" "+word,fontsize=size)<=width:
            lines[-1]+=" "+word
        else:
            lines.append(word)
    return lines
def para(y,value,width=501,size=11,x=46,color=ink):
    for l in wrap(value,width,size):
        txt(x,y,l,size,color=color)
        y+=size*1.55
    assert y<795,(page.number+1,y,value)
    return y+8
def heading(y,value):
    txt(46,y,value,16,"B",teal)
    return y+24
def start(section,title,subtitle):
    global page
    page=doc.new_page(width=595,height=842)
    for key,font in fonts.items():
        page.insert_font(fontname=key,fontbuffer=font.buffer)
    txt(46,44,"FURNACE LINING STUDY",9,"B",teal)
    txt(372,44,section.upper(),8,"B",muted)
    line(46,56,549,56,teal,1)
    txt(46,100,title,25,"T")
    y=para(127,subtitle,size=11,color=muted)
    line(46,794,549,794)
    txt(46,812,"Python simulation  /  3 December 2026",8,"R",muted)
    txt(514,812,f"{page.number+1:02}",9,"B",teal)
    toc.append([1,title,page.number+1])
    return y+11
def table(y,headers,values,widths,rh=28,size=10):
    x0=46
    assert sum(widths)<=506
    page.draw_rect((x0,y,x0+sum(widths),y+rh),color=None,fill=pale)
    for i,row in enumerate([headers,*values]):
        yy=y+i*rh
        x=x0
        for j,(val,w) in enumerate(zip(row,widths)):
            f="B" if i==0 or j==0 else "R"
            fontsize=size-.4 if i==0 else size
            assert fonts[f].text_length(str(val),fontsize=fontsize) < w-6,(val,w)
            txt(x+4,yy+rh*.65,val,fontsize,f,teal if i==0 else ink)
            x+=w
        line(x0,yy+rh,x0+sum(widths),yy+rh)
    return y+(len(values)+1)*rh+24
def leadchart(y):
    left,right,top,bottom=87,535,y+12,y+154
    for tick in [0,400,800,1200]:
        yy=bottom-tick/1200*(bottom-top)
        line(left,yy,right,yy)
        txt(49,yy+3,str(tick),9,"R",muted)
    for tick in [0,50,100,150,200]:
        xx=left+tick/200*(right-left)
        txt(xx-7,bottom+15,str(tick),8,"R",muted)
    profiles=rows("lead_profiles.csv")
    for brick,col in [("JM26",rust),("JM23",teal)]:
        for grade in (brick,"board","micro","steel"):
            points=sorted((float(r["x_mm"]),float(r["temperature_C"])) for r in profiles if r["brick"]==brick and r["grade"]==grade)
            coords=[(left+x/200*(right-left),bottom-v/1200*(bottom-top)) for x,v in points]
            page.draw_polyline(coords,color=col,width=1.7)
    txt(80,top-5,"Temperature (°C)",8,"R",muted)
    txt(260,bottom+30,"Depth from hot face (mm)",9,"R",muted)
    txt(360,top-6,"JM23",9,"B",teal)
    txt(404,top-6,"JM26",9,"B",rust)
    return bottom+55

def generate():
    y=start("Research findings","Furnace lining under cyclic heat","A four-stack study of heat loss, shell temperature and brick stress at a prescribed 1,200 °C hot face.")
    y=heading(y,"Which wall lost the least heat?")
    y=para(y,"A wall with 98 mm of Morgan JM23 insulating firebrick, 50 mm of Superwool Plus Board and 50 mm of Promat MICROTHERM PANEL–1000R gave the lowest steady heat loss among designs meeting the temperature screens. Including the 1.5 mm steel shell, the wall is 199.5 mm thick.")
    y=table(y,["Heat loss","Outer shell","Board hot side","Panel hot side"],[["444.94 W/m²","61.98 °C","969.38 °C","838.29 °C"]],[125,110,138,128],35,12)
    y=para(y,"At the same thicknesses, substituting JM26 raised heat loss to 501.56 W/m² and brought the board to 1,050.05 °C, above its 1,000 °C continuous-use value. This comparison holds all other inputs fixed. [S01, S02, S04]")
    y=heading(y+4,"Could the selected wall withstand the cycle?")
    y=para(y,"Under the central bonded plane-strain assumptions, the lead wall reached 2.10 MPa peak brick tension at the end of cooling. Dividing its supplier cold bending strength by this stress gives 0.476. The study requires 1.5. Physical suitability remains unresolved because hot tensile strength, temperature-dependent stiffness and installed restraint are unknown. [S01, M03, M07, M14]")
    y=heading(y+4,"Extent of the calculation")
    y=para(y,"The direct Python solver screened 4,708,548 grade-and-thickness combinations. Of these, 133,166 met the thermal criteria. The new surrogate models used 45,000 thermal cases and a library of 8,330 unique nominal B/D finite-element cases. A separate set of 16 conditional FE runs examined the two JM23 thermal leaders.")
    y=para(y,"The 114 supplier property entries include 77 additions to the earlier registers. The source index identifies five supplier sheets, 25 other method or background sources and 30 entries retained from the original literature screen.")
    y=start("Model specification","How the wall was modeled","Each result describes one square metre of an uninterrupted, flat side wall. The search uses integer layer dimensions in hot-to-cold order.")
    y=table(y,["Stack","Layer order","Thickness bounds (mm)"],[
        ["A","SK36 / insulating brick / fibre blanket","20–65 / 25–115 / 12–50"],
        ["B","Insulating brick / fibre board / micro panel","25–115 / 10–50 / 10–50"],
        ["C","Fibre board / fibre blanket","25–100 / 12–50"],
        ["D","Insulating brick / micro panel","25–115 / 10–50"]],[47,260,194],27,10)
    y=heading(y,"Steady heat balance")
    y=para(y,"Within layer i, the integral of k(T) from the cold face to the hot face equals q × thickness. Across each material contact, the temperature drop is q/500, with contact conductance in W/(m² K). At the exterior, q equals convection plus radiation to air and surroundings at 30 °C. The film coefficient is 8 W/(m² K) and shell emissivity is 0.8. Radiation uses absolute temperature.")
    y=para(y,"The solver linearly interpolates the tabulated conductivities and holds each endpoint constant outside its test range. It solves for shell temperature by bisection, requiring a reconstructed hot face within 0.00002 °C of the imposed value. Steel uses an assumed conductivity of 45 W/(m K).")
    y=heading(y,"Transient temperature and brick stress")
    y=para(y,"The hot face starts at 30 °C, rises to 1,200 °C at 5 °C/min, holds for two hours, cools at 3 °C/min and stays at 30 °C for five hours. Implicit finite volumes supply the temperature histories to a bonded, linear-elastic, 2D plane-strain model. The bottom edge has zero vertical displacement and one lower corner has zero horizontal displacement. The response is peak principal tension in the hot brick over the cycle.")
    y=para(y,"A 200 mm cap includes the shell. The exterior limit is 80 °C. Board and blanket use continuous-use ratings. Brick and microporous panel classification temperatures serve as provisional filters. No SK36 continuous-use limit is assumed. Thermal screening covers the equilibrium hold condition. Door losses, corners, anchors, gaps, creep and measured operating cycles are outside this model. [S01–S05, M14, M18]")
    y=start("Materials and evidence","What entered the retraining","The material register links every value to its supplier, page, property, grade, units and tabulated temperature where applicable.")
    y=table(y,["Source","Materials","Rows","k(T) points"],[
        ["S01  Morgan","JM23, JM26, JM26HD, JM28, JM30, JM30HA","53","29"],
        ["S02  Promat","MICROTHERM PANEL–1000R and –1200","22","8"],
        ["S03  Morgan","Superwool Plus Blanket, 64/96/128 kg/m³","24","15"],
        ["S04  Morgan","Superwool Plus Board","10","5"],
        ["S05  SRIC","Dense SK36 brick","5","4"]],[89,278,62,72],27,9.5)
    y=heading(y,"From material tests to wall predictions")
    y=para(y,"The 61 conductivity points define 13 commercial grade or density curves. The solver combines these into 45 layer assemblies. Each assembly receives the same 1,000 geometry samples as the other assemblies in its stack. This paired design isolates grade substitution at matched thickness. Eight additional grade or density variants extend the original five materials.")
    y=para(y,"The remaining 53 entries cover density, strength, heat capacity or temperature ratings. Density and cold bending strength enter the JM23 candidate FE checks. Cold crushing strength describes a different loading mode. A rating shared by multiple blanket densities appears once per grade. None of these rows represents a separately instrumented furnace.")
    y=para(y,"The board sheet lists a 1,200 °C classification temperature and 1,000 °C continuous use. The historical Australian blanket sheet supplies all three blanket density curves; it is identified separately from the 2025 board sheet. Promat heat capacities were converted from kJ/(kg K) to J/(kg K). [S02–S04]")
    y=heading(y,"Temperature coverage")
    y=para(y,"JM23 conductivity ends at 1,000 °C, while the modeled hot face is 1,200 °C. The 1000R panel ends at 800 °C and reaches 838 °C in the lead wall. Extending the last measured slopes to 1,200 °C increases the lead wall’s predicted heat loss from 444.94 to 450.92 W/m². This sensitivity describes one extrapolation choice. [S01, S02]")
    y=start("Direct thermal results","Where temperature limits were met","Each material assembly was evaluated across the complete permitted whole-millimetre grid. Counts include repeated geometries paired with different grades.")
    y=table(y,["Stack","Assemblies","Cases","Thermal passes","Nominal passes"],[
        ["A","18","2,830,860","0","0"],["B","12","1,824,024","130,592","7,362"],
        ["C","3","8,892","0","0"],["D","12","44,772","2,574","173"],
        ["Total","45","4,708,548","133,166","7,535"]],[56,83,110,122,130],25,10)
    y=para(y,"All C stacks place the board directly at 1,200 °C. All A stacks exceed the shell limit. The best qualifying two-layer D uses 115 mm JM23 and 50 mm 1000R. Its heat loss is 491.00 W/m² and its shell reaches 65.07 °C. That wall is 166.5 mm thick including the shell.")
    y=heading(y,"Temperature across the 98 / 50 / 50 mm B wall")
    y=leadchart(y)
    y=para(y,"The board begins at 98 mm. Changing only the hot-face brick moves its hot-side temperature by 80.67 °C. In the JM23 case, changing the film coefficient from 6 to 12 W/(m² K) shifts the shell from 66.81 to 55.21 °C. Scaling all lining conductivities by ±15% yields 379.35 to 510.15 W/m². These one-at-a-time perturbations give scenario outcomes, without probabilities.")
    y=start("Surrogate evaluation","How well did the models predict?","Errors below compare predictions with direct Python simulations at held-out thicknesses. RMSE is the root mean square error in the target’s physical units.")
    y=para(y,"Each assembly used 700 fit, 150 tuning and 150 test cases. Geometry assignments were shared across all grades within each stack. The model received layer dimensions, an approximate resistance-based heat flux and resistance fractions. The transformation uses only known input properties and dimensions. Grade identity selects the fitted assembly.")
    y=para(y,"Cubic ridge, quartic ridge and Extra Trees competed on tuning RMSE divided by each target’s fit-set standard deviation and averaged across targets. Quartic ridge won for all 45 assemblies. Winners refit on the 850 development geometries per assembly. Test metrics below pool the held-out predictions across grades within each stack. [M13, M25]")
    y=table(y,["Stack","Test cases","Flux RMSE","Shell RMSE","Layer 2 / 3 RMSE"],[
        ["","", "W/m²","°C","°C / °C"],["A","2,700","0.476","0.0148","0.0115 / 0.0673"],
        ["B","1,800","0.272","0.0151","0.0683 / 0.1714"],["C","450","0.283","0.0098","0.1340 / —"],
        ["D","1,800","0.111","0.0059","0.0381 / —"]],[54,84,104,109,150],25,10)
    y=para(y,"Among 6,750 thermal test cases, 222 passed the direct screen. The surrogates made zero false-pass and zero false-reject decisions there. The largest B third-layer hot-face error was 3.11 °C. The exhaustive search used direct solves for every acceptance decision. Grade families outside the registered assemblies have no test coverage.")
    y=heading(y,"Structural model fitting")
    y=para(y,"The nominal B and D libraries contain 7,761 and 569 unique FE geometries. The study added 256 simulations per stack and reserved 64 from each for a fresh test. All previous 30-point test sets also stayed excluded from fitting. Remaining geometries were split within each thermal pass/fail stratum. A Matérn Gaussian process competed with the three thermal model families, using at most 512 farthest-point-selected development geometries. The Gaussian process won both stacks. [L28]")
    y=start("Structural results","What the strength screen shows","The structural surrogate predicts peak brick tension. The reported screening ratio divides supplier cold modulus of rupture by that tension.")
    y=table(y,["Structural test","B","D"],[
        ["All held-out FE geometries","1,244","166"],
        ["Peak stress RMSE, all held out (MPa)","0.000531","0.001990"],
        ["Peak stress RMSE, fresh 64 per stack (MPa)","0.002060","0.001983"],
        ["Ratio RMSE, original 30: earlier model","0.002687","0.002300"],
        ["Ratio RMSE, original 30: retrained model","0.000408","0.000714"]],[306,97,98],26,10)
    y=para(y,"The fresh FE points sample geometries absent from the earlier library. All thermally qualified nominal designs had already been solved, so the fresh sample tests the remaining region. The earlier Gaussian-process surrogates predicted the ratio directly. The retrained model derives it from predicted stress. Both comparisons use the same geometry IDs and directly calculated ratios.")
    y=heading(y,"Direct FE checks on the thermal leaders")
    y=table(y,["Case","Peak tension","Cold ratio","Required allowable¹"],[
        ["JM23 B, central","2.101 MPa","0.476","3.152 MPa"],
        ["JM23 B, refined","2.107 MPa","0.475","3.160 MPa"],
        ["JM23 D, central","2.633 MPa","0.380","3.949 MPa"],
        ["JM23 D, refined","2.641 MPa","0.379","3.961 MPa"]],[147,109,92,153],24,10)
    y=para(y,"¹ Required allowable equals 1.5 times the modeled tensile peak. JM23 uses the source density of 480 kg/m³ and cold flexural strength of 1.0 MPa. The central scenario assumes E = 3 GPa, ν = 0.20, α = 5 × 10⁻⁶/K and cp = 1,000 J/(kg K). Varying E alone from 1 to 6 GPa changes the lead B ratio from 1.192 to 0.254. The refined run halves the central mesh spacing and time step and increases the height resolution. [S01, M03, M07]")
    y=para(y,"Across the 7,535 thermally eligible original-grade designs, the direct nominal maximum ratio was 0.725 (B, 92/49/28 mm). The thermal expansion to 45 assemblies contains 133,166 thermal passes. Structural conclusions for alternative grades cover only the two JM23 leaders under the stated assumptions.")
    y=start("Verification and use","Reproducing and interpreting the study","The package includes the original nominal study, the reference expansion, trained models, geometry assignments and per-case predictions.")
    y=heading(y,"Independent numerical checks")
    y=para(y,"The direct steady solver reproduced the previous nominal thermal-pass counts for all four stacks. The audit recomputed all 6,750 held-out thermal balances and reloaded all 47 saved models to check their predictions against the exported CSVs. It also checked that each stack’s thickness tuple stayed in the same split across material variants.")
    y=para(y,"In the baseline solver checks, the analytical plane-strain coupon stress was 150 kPa. The computed value agreed to floating-point precision. For a 100 °C slab temperature step, peak error fell from 0.269 °C to 0.066 °C as spatial and temporal resolution increased. A second steady solver agreed within 0.000001 W/m² on 150 nominal B cases. These checks address numerical implementation. [M06, M14, M15]")
    y=heading(y,"Evidence needed to evaluate a real installation")
    y=para(y,"Measure the hot face, layer interfaces and outer shell on a panel with recorded thicknesses, joints, restraint, heating schedule and ambient conditions. A paired steady heat-flux measurement can test both the loss rate and the predicted temperature profile. Grade-specific hot mechanical data and a cycling test would address the largest remaining uncertainty in the stress screen. [M03, M07, M08, M21, M22]")
    y=para(y,"The nominal project includes a heat-loss versus illustrative material-cost tradeoff and sensitivity to restraint. Alternative grades have no supplier price quotes or installed cost basis here. The lowest-loss candidate therefore answers a thermal question only. An 80 °C shell is a design threshold; any personnel-contact assessment requires exposure-specific information. [M24]")
    y=heading(y,"Run and inspect")
    y=para(y,"Start in README.md and run python run_reference_study.py to regenerate the new numerical results. predict_lining.py accepts a stack, grade identifiers and hot-to-cold dimensions. The retrained directory includes reference_data.csv, source_index.csv, direct_grade_screen.csv, thermal_test.csv.gz, structural_comparison.csv, lead_FE_scenarios.csv and models.joblib. Runtime versions are recorded in runtime.json. The original seven-page nominal report is also in the project.")
    entries=rows("source_index.csv")
    for offset in range(0,len(entries),10):
        group=entries[offset:offset+10]
        y=start("Source index",f"Sources {offset+1}–{offset+len(group)}","Select a title to open the source. S entries supplied numeric data, M entries support methods and interpretation, and L entries come from the original literature screen.")
        for row in group:
            code=row["source_id"]
            txt(46,y,code,10,"B",teal)
            title=row["title_or_topic"]
            title_lines=wrap(title,440,10.2,"B")
            for j,l in enumerate(title_lines):
                txt(91,y+j*14,l,10.2,"B")
            end=y+(len(title_lines)-1)*14
            page.insert_link({"kind":fitz.LINK_URI,"from":fitz.Rect(90,y-11,543,end+3),"uri":row["url"]})
            note=row["issuer_or_author"] if code.startswith("S") else row["use_in_study"]
            if len(note)>145: note=textwrap.shorten(note,width=145,placeholder="…")
            yy=end+14
            for l in wrap(note,447,8.8):
                txt(91,yy,l,8.8,"R",muted)
                yy+=12
            line(46,yy-2,549,yy-2)
            y=yy+13
        assert y<792,(offset,y)
    doc.set_toc(toc)
    doc.set_metadata({"title":"Furnace lining under cyclic heat","subject":"Reference-backed thermal and structural simulation and surrogate retraining"})
    doc.subset_fonts()
    doc.save(ROOT/"Furnace_Reference_Study.pdf",garbage=4,deflate=True)


if __name__=="__main__":
    generate()

