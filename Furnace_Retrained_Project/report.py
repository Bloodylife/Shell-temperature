"""Render the final results PDF from the supplied CSVs; no external services needed."""
import csv
from pathlib import Path
import textwrap
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
from matplotlib.lines import Line2D

P=Path(__file__).resolve().parent
TEAL="#126863";INK="#183246"; MUTED="#4c606e"; GOLD="#a45227"
BLUE="#3e7295"; BG="#eaf3f2"
plt.rcParams.update({"font.family":"DejaVu Sans","font.size":9,"axes.spines.top":False,
                     "axes.spines.right":False,"pdf.fonttype":42})
def read(name):
    with (P/name).open(encoding="utf8",newline="") as f:return list(csv.DictReader(f))
def series(rows,k):return np.array([float(r[k]) for r in rows])
def page(n,title,sub):
    f=plt.figure(figsize=(8.27,11.69),facecolor="white")
    f.add_artist(Line2D([.065,.935],[.951,.951],transform=f.transFigure,color=TEAL,lw=2))
    f.text(.065,.963,"COMPUTATIONAL HEAT TRANSFER   /   FURNACE LINING",fontsize=8.5,color=TEAL,weight="bold")
    f.text(.065,.901,title,fontsize=23,color=INK,weight="bold",va="center")
    f.text(.065,.854,textwrap.fill(sub,94),fontsize=11,color=MUTED,linespacing=1.4,va="center")
    f.add_artist(Line2D([.065,.935],[.050,.050],transform=f.transFigure,color="#becdcf",lw=.6))
    f.text(.065,.031,"Python numerical study  •  1200 °C flat wall",fontsize=8,color=MUTED)
    f.text(.935,.031,f"{n} / 7",fontsize=8,ha="right",color=MUTED)
    return f
def para(f,y,s,lead=False):
    f.text(.067,y,textwrap.fill(s,78 if lead else 96),fontsize=13 if lead else 10.3,
           linespacing=1.45,va="top",color=TEAL if lead else INK)
def heading(f,y,s):f.text(.067,y,s,fontsize=13.5,weight="bold",color=TEAL,va="top")
def table(f,y,head,rows,ws=None,fontsize=9.8,height=.04):
    ax=f.add_axes([.067,y-height*(1+len(rows)),.866,height*(1+len(rows))]);ax.axis("off")
    tb=ax.table(cellText=rows,colLabels=head,colWidths=ws,cellLoc="left",colLoc="left",bbox=[0,0,1,1])
    tb.auto_set_font_size(False);tb.set_fontsize(fontsize)
    for (i,j),cell in tb.get_celld().items():
        cell.set_linewidth(.55);cell.set_edgecolor("white")
        cell.PAD=.075
        cell.set_facecolor(TEAL if i==0 else (BG if i%2 else "#f5f8f8"))
        cell.set_text_props(color="white" if i==0 else INK,weight="bold" if i==0 else "normal")
def done(pdf,f):pdf.savefig(f);plt.close(f)
def fmt(r,key,n=2):return f"{float(r[key]):.{n}f}"

def render():
    summary=read("thermal_summary.csv"); bn=read("B_best_ratio_refinement.csv")
    dr=read("refined_D.csv"); b_all=read("B_all_thermal_candidates_FE.csv")
    d_all=[r for r in read("direct_D.csv") if r["thermal_pass"]=="True"]
    nthermal=len(b_all)+len(d_all)
    best_b=max(b_all,key=lambda r:float(r["SF_proxy"]))
    bgeom="/".join(str(int(float(best_b['t_'+n]))) for n in ('ifb','board','micro'))
    best_d=max(d_all,key=lambda r:float(r["SF_proxy"]))
    no_pass=all(float(r["SF_proxy"])<1.5 for r in b_all+d_all)
    if not no_pass:raise RuntimeError("Results changed: revise interpretation before rendering.")
    with (P/"four_stack_results.csv").open("w",encoding="utf8",newline="") as f:
        w=csv.writer(f)
        w.writerow(["stack","admissible_geometries","thermal_pass","direct_stress_checks_on_thermal_pass",
                    "all_constraints_pass","minimum_shell_C","max_ratio_on_thermal_pass"])
        for r in summary:
            subset={"A":[],"B":b_all,"C":[],"D":d_all}[r["stack"]]
            assert len(subset)==int(r["thermal_pass"])
            ratio=max((float(v["SF_proxy"]) for v in subset),default=None)
            w.writerow([r["stack"],r["designs"],r["thermal_pass"],len(subset),0,r["lowest_shell_C"],ratio])
    with PdfPages(P/"Python_Furnace_Report.pdf",metadata={"Title":"Four-stack furnace lining study in Python"}) as pdf:
        f=page(1,"Four-stack furnace lining study","Thermal feasibility, transient refractory stress and cost sensitivity for a proposed laboratory furnace")
        para(f,.797,f"Of 315,967 complete wall geometries, {nthermal:,} passed the steady temperature limits. Direct transient and structural solves found zero that also reached the proposed strength ratio of 1.5.",True)
        table(f,.658,["Stack","Material order¹","Geometries","Thermal pass","Full pass"],[
            [r["stack"],{"A":"SK36 / JM26 / blanket","B":"JM26 / board / micro","C":"Board / blanket","D":"JM26 / micro"}[r["stack"]],
             f"{int(r['designs']):,}",f"{int(r['thermal_pass']):,}","0"] for r in summary],[.09,.40,.17,.19,.15])
        para(f,.431,"¹ From hot face to cold side. Every stack ends with a 1.5 mm steel shell. “Micro” is the microporous panel. The full screen requires acceptable shell and material temperatures, total thickness at most 200 mm, and a strength ratio of at least 1.5.")
        heading(f,.311,"What governs the result")
        para(f,.274,"The coolest A shell reached 106.71 °C. The coolest C shell reached 91.58 °C, and C also exposes a 1000 °C continuous-use board to the 1200 °C boundary. B and D can meet the thermal targets. Their calculated brick tension during the operating cycle is the controlling limitation.")
        para(f,.145,"The strength calculation uses cold flexural strength, assumed elastic properties and idealized bonding. This identifies a limitation of the proposed design case; physical failure and operating safety require independent material and furnace evidence.")
        done(pdf,f)

        f=page(2,"Materials and governing equations","The same operating cycle and total wall envelope are used for all four architectures.")
        table(f,.799,["Stack","Layer thickness ranges, mm","Lowest shell, °C","Geometry at minimum, mm"],
              [[r["stack"],{"A":"20–65 / 25–115 / 12–50","B":"25–115 / 10–50 / 10–50","C":"25–100 / 12–50","D":"25–115 / 10–50"}[r["stack"]],
                fmt(r,"lowest_shell_C"),r["lowest_shell_design_mm"]] for r in summary],[.09,.37,.21,.33],height=.038)
        heading(f,.574,"Steady thermal calculation")
        para(f,.537,"For unit area, the integral of conductivity k(T) from the cold to hot side equals q times layer thickness. The temperature jump at each contact equals q / h_c. A bisection on exterior temperature balances conduction with convection plus fourth-power radiation to the room. The discrete grid uses one-millimetre increments.")
        para(f,.433,"The hot face is 1200 °C. The ambient air and radiative surroundings are 30 °C, exterior h is 8 W/m²K, emissivity is 0.8, and h_c is 500 W/m²K at each interface. Limits are 80 °C at the shell and 1000 °C at the selected fibre board, blanket and microporous hot faces. The microporous classification temperature is a provisional use limit.")
        heading(f,.304,"Transient and structural calculation")
        para(f,.267,"The hot face rises at 5 °C/min, holds for two hours, cools at 3 °C/min and then stays at 30 °C for five hours. An implicit finite-volume model supplies temperatures to a bonded, plane-strain finite-element panel. Four-node elements use 2×2 Gauss integration; the base has a vertical restraint and one corner has a horizontal restraint.")
        para(f,.134,"The screening ratio is 1.5 MPa divided by maximum tensile principal stress in the JM26 brick. The 1.5 MPa numerator is a room-temperature bending measurement. Every reported ratio assumes a 3 GPa brick modulus unless specifically varied.")
        done(pdf,f)

        f=page(3,"Where cooling creates tensile stress","Stack B baseline · 70 mm firebrick, 30 mm fibre board, 30 mm microporous panel and 1.5 mm steel")
        para(f,.801,"Equilibrium heat loss is 798.41 W/m², with the shell at 84.70 °C. The fibre-board hot face reaches 1029.04 °C and the microporous panel reaches 895.84 °C. The largest calculated brick tension occurs during cooling, around 39,960 s.",True)
        profile=read("baseline_profiles.csv")
        ax=f.add_axes([.13,.472,.72,.183])
        for tm,c in zip(sorted(set(series(profile,"time_s"))),[GOLD,TEAL,BLUE,"#825285"]):
            sel=[r for r in profile if float(r["time_s"])==tm]
            ax.plot(series(sel,"x_mm"),series(sel,"temperature_C"),label=f"{tm/3600:.1f} h",color=c,lw=1.8)
        for x in (70,100,130):ax.axvline(x,color="#b7c8c8",lw=.7)
        ax.set(xlabel="Distance from hot face (mm)",ylabel="Temperature (°C)",title="Temperature across the complete wall");ax.legend(ncol=4,fontsize=7,frameon=False)
        field=read("baseline_stress_field.csv")
        xs=sorted({float(r["x1_mm"]) for r in field}|{float(r["x2_mm"]) for r in field})
        ys=sorted({float(r["y1_mm"]) for r in field}|{float(r["y2_mm"]) for r in field})
        z=np.array([float(r["principal1_MPa"]) for r in field]).reshape(len(ys)-1,len(xs)-1)
        ax=f.add_axes([.13,.173,.67,.173]); im=ax.pcolormesh(xs,ys,z,cmap="coolwarm",shading="flat")
        ax.set(xlabel="Distance into the brick (mm)",ylabel="Panel height (mm)",title="Largest principal stress in the brick at the critical time")
        cb=f.colorbar(im,cax=f.add_axes([.825,.173,.016,.173]));cb.set_label("MPa",fontsize=8)
        para(f,.092,"Element-centre values are shown. Positive values indicate tension. The baseline heat-loss and temperature figures refer to equilibrium; the plots on this page show the operating cycle.")
        done(pdf,f)

        f=page(4,"Temperature and cost tradeoffs","Six representative thermal-only choices were checked on a finer transient and structural mesh.")
        tr=read("tradeoff_fine_checks.csv")
        table(f,.794,["Stack / role","Layers (mm)","USD/m²¹","q (W/m²)","Shell (°C)","Ratio"],
              [[r["stack"]+"  "+{"min_cost":"Low cost","min_flux":"Low loss","balanced":"Balanced"}[r["role"]],r["layers_mm"],fmt(r,"scenario_USD_m2"),fmt(r,"q_W_m2",1),fmt(r,"T_shell"),fmt(r,"ratio",3)] for r in tr],
              [.21,.20,.16,.15,.16,.12],height=.035)
        front=read("thermal_only_front.csv")
        ax=f.add_axes([.14,.255,.715,.19])
        for name,color in [("B",TEAL),("D",GOLD)]:
            subset=[r for r in front if r["stack"]==name]
            ax.plot(series(subset,"scenario_USD_m2"),series(subset,"q_W_m2"),label="Stack "+name,color=color)
        ax.set(xlabel="Illustrative lining material cost (USD/m²)",ylabel="Heat loss (W/m²)",title="Nondominated designs after thermal screening only");ax.legend(frameon=False)
        para(f,.176,"¹ Scenario prices are 1.2, 4 and 15 USD/kg for JM26, fibre board and microporous panel. The material-only calculation excludes shell, installation and waste. Lower flux or lower cost did not overcome the tensile criterion. No fully qualifying Pareto front resulted.")
        done(pdf,f)

        f=page(5,"Model accuracy and uncertainty","Three distinct checks address numerical error, surrogate interpolation and uncertain physical inputs.")
        heading(f,.795,"Analytical and mesh checks")
        para(f,.758,"For a homogeneous slab with a 100 °C boundary step, the worst error against the Fourier-series solution fell from 0.269 °C (50 cells, 2 s) to 0.066 °C (200 cells, 0.5 s). A uniformly cooled plane-strain coupon reproduced 0.150 MPa tensile stress. Two steady implementations agreed within 0.00001 in their output units on all 150 original B cases.")
        table(f,.613,["Highest-ratio thermal case","Production ratio","2 mm / 120 s","1 mm / 120 s"],
              [[f"B   {bgeom} mm",fmt(bn[0],"SF_proxy",4),fmt(bn[1],"SF_proxy",4),fmt(bn[-1],"SF_proxy",4)],
               [f"D   {best_d['t_ifb']} / {best_d['t_micro']} mm",fmt(best_d,"SF_proxy",4),fmt(dr[0],"SF_proxy",4),fmt(dr[-1],"SF_proxy",4)]],
               [.36,.22,.22,.20],height=.037)
        heading(f,.467,"Surrogates")
        bs=next(r for r in read("B_targeted_scores.csv") if r["target"]=="SF_proxy")
        ds=next(r for r in read("D_model_scores.csv") if r["target"]=="SF_proxy" and r["split"]=="broad_holdout")
        para(f,.430,f"Gaussian processes, random forests and a neural network were compared. For the strength ratio, RMSE was {float(bs['RMSE']):.5f} on 150 new thermally qualified B cases and {float(ds['RMSE']):.5f} on 30 broad D holdouts. The final feasibility count uses direct thermal and structural solutions. The earlier B surrogate counted 7,354 thermal passes; the direct grid gives 7,362.")
        heading(f,.311,"Physical uncertainty")
        para(f,.272,"Varying the assumed B baseline brick modulus from 1.5 to 6 GPa changed the ratio from 1.36 to 0.52. In the selected 91/39 mm D case, reducing exterior h from 8 to 6 W/m²K raised the shell from 79.91 to 86.71 °C. That case has little margin even on temperature alone.")
        para(f,.152,"Thickness sensitivity in D is evaluated over the full two-variable rectangle. In B it is evaluated over the stated independent subrectangle. Material stiffness, contacts, boundary conditions and other scenario variations are recorded separately in the CSV files.")
        done(pdf,f)

        f=page(6,"Dependence on assembly restraint","A sensitivity test changes mechanical restraint while preserving each geometry and its computed temperatures.")
        modes=read("mechanical_alternatives.csv")
        order=["bonded plane strain","bonded plane stress","isolated hot brick plane strain","isolated hot brick plane stress"]
        case_names=["B baseline","B thermal candidate","D thermal candidate"]
        def ratio(case,model):
            return fmt(next(r for r in modes if r["case"]==case and r["mechanical_model"]==model),"strength_ratio",3)
        table(f,.797,["Mechanical representation","B: 70/30/30","B: 92/49/28","D: 91/39"],
              [[m.capitalize(),*[ratio(c,m) for c in case_names]] for m in order],[.48,.18,.18,.16],height=.042,fontsize=9)
        para(f,.545,"Values are the strength ratio. Plane strain restrains out-of-plane expansion. Plane stress allows the out-of-plane strain to adjust so the out-of-plane stress is zero. The isolated-brick calculation keeps the same thermal history inside the brick and removes mechanical load transfer from the other layers.")
        heading(f,.398,"Why restraint matters")
        para(f,.357,"The baseline ratio rises from 0.863 under bonded plane strain to 1.711 for the isolated brick in plane stress. Its shell still exceeds 80 °C and its fibre board exceeds 1000 °C, so that change alone cannot qualify the baseline. The two thermally admissible candidates shown also remain below 1.5 in these additional checks.")
        para(f,.216,"The isolated brick is a limiting sensitivity case. It does not establish that installed joints slide freely. A measured assembly configuration, heating-cycle data and grade-specific mechanical properties would be needed to select the appropriate representation.")
        done(pdf,f)

        f=page(7,"Reproduction and evidence","The report, source code, input assumptions, grids, direct solves and figure data are included in the accompanying project.")
        heading(f,.797,"Run the study")
        para(f,.758,"Install the packages in requirements.txt under Python 3.12. Run python run_all.py --workers 4 from the extracted project folder. It regenerates the models, screens, uncertainty checks and this report. To regenerate only the report from the supplied results, run python report.py.")
        heading(f,.645,"What the evidence supports")
        para(f,.605,f"The four tested stacks have no qualifying nominal geometry at the stated limits. The highest direct ratio for a thermally acceptable B design was {float(best_b['SF_proxy']):.3f}; the D maximum was {float(best_d['SF_proxy']):.3f}. The full strength results cover all {nthermal:,} thermal passes. A and C were eliminated on temperature alone. The cold bending-strength proxy and bonded linear elasticity bound the scope of this conclusion.")
        para(f,.476,"All grade curves were interpolated linearly with endpoint clamping outside the measured temperature range. The package identifies these approximations and the inputs taken as engineering assumptions. Full-text literature appraisal, hot tensile and stiffness data, actual supplier prices and comparison with measured furnace temperatures remain open.")
        heading(f,.346,"Material data sources")
        sources=[("Morgan Advanced Materials – JM insulating firebrick series, JM26", "https://www.morganthermalceramics.com/media/5beap13n/jm-ifb-series_eng.pdf"),
                 ("Morgan Advanced Materials – Superwool Plus Board","https://www.morganthermalceramics.com/media/4917/superwool-boards_global_eng.pdf"),
                 ("Promat – MICROTHERM PANEL, 1000R","https://media.promat.com/pi508572/original/706237218/microtherm-panel_tds_en.pdf"),
                 ("SRIC high-alumina brick catalogue – SK36, page 24","https://www.tssrefractory.com/wp-content/uploads/2017/08/High-Alumina-Bricks.pdf#page=24"),
                 ("Morgan thermal blanket – Australian data sheet, 128 kg/m³, page 2","https://www.comfortech.co.nz/media/ljbnzyn3/morgan_advanced_materials_superwool_plus_datasheet.pdf#page=2")]
        for i,(label,url) in enumerate(sources):
            f.text(.067,.306-.034*i,label,fontsize=9.5,color=BLUE,url=url)
        para(f,.108,"The property registers include data-sheet URLs, units and source temperatures. A separate screening register lists 30 research and computational-method references.")
        done(pdf,f)
if __name__=="__main__":render()
