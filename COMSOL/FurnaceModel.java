import com.comsol.model.*;
import com.comsol.model.util.*;
import java.util.Arrays;

// Generate the bulk and locally refined meshes from the same layer dimensions.
public class FurnaceModel {
 static final String CASE="JM23_steady";
 static final String DIRECTORY="OUTPUT_FOLDER/";
 static final boolean cycle=CASE.contains("cycle");
 static final boolean fine=CASE.contains("fine");
 static final boolean tight=CASE.contains("60s");
 static final boolean jm26=CASE.contains("JM26");
 static final boolean split=CASE.contains("split")||CASE.contains("joint");
 static final boolean joint=CASE.contains("joint");
 static final String heatOut="8[W/(m^2*K)]*(T-303.15[K])+0.8*5.670374419e-8[W/(m^2*K^4)]*(T^4-(303.15[K])^4)";
 static void function(Model m,String name,double[] x,double[] y,String arg,String unit){
  m.func().create(name,"Interpolation");
  var f=m.func(name);f.set("funcname",name);String[][] values=new String[x.length][2];
  for(int i=0;i<x.length;i++){values[i][0]=Double.toString(x[i]);values[i][1]=Double.toString(y[i]);}
  f.set("table",values);f.set("interp","linear");f.set("extrap","const");f.set("argunit",arg);f.set("fununit",unit);
 }
 static void table(Model m,String name,String[] headers,double[][] rows) throws Exception {
  m.result().table().create(name,"Table");var tab=m.result().table(name);tab.setColumnHeaders(headers);tab.setTableData(rows);tab.save(DIRECTORY+CASE+"_"+name+".csv");
 }
 public static void main(String[] args) throws Exception {
  Model m=ModelUtil.create("Furnace");m.label(CASE+".mph");
  m.component().create("comp1",true);var c=m.component("comp1");c.geom().create("geom1",2);var geom=c.geom("geom1");
  double near=fine?.001:.002;
  double[] edges={0,near,.098-near,.098,.148,.198,.1995};
  for(int i=0;i<6;i++){int parts=split?2:1;for(int j=0;j<parts;j++){String tag="r"+(i+1)+"y"+j;geom.create(tag,"Rectangle");geom.feature(tag).set("pos",new double[]{edges[i],j*.1/parts});geom.feature(tag).set("size",new double[]{edges[i+1]-edges[i],.1/parts});}}
  geom.run();
  function(m,"kbrick",jm26?new double[]{673.15,873.15,1073.15,1273.15,1373.15}:new double[]{673.15,873.15,1073.15,1273.15},jm26?new double[]{.25,.27,.30,.33,.33}:new double[]{.14,.16,.17,.19},"K","W/(m*K)");
  function(m,"kboard",new double[]{473.15,673.15,873.15,1073.15,1273.15},new double[]{.05,.08,.11,.15,.19},"K","W/(m*K)");
  function(m,"kpanel",new double[]{473.15,673.15,873.15,1073.15},new double[]{.023,.026,.031,.039},"K","W/(m*K)");
  function(m,"cppanel",new double[]{473.15,673.15,873.15,1073.15},new double[]{920,1000,1040,1080},"K","J/(kg*K)");
  function(m,"Tcycle",new double[]{0,14040,21240,44640,62640},new double[]{303.15,1473.15,1473.15,303.15,303.15},"s","K");
  String[] matnames={jm26?"JM26":"JM23","Superwool Plus Board","MICROTHERM PANEL 1000R","Steel"};
  String[] ks={"kbrick(T)","kboard(T)","kpanel(T)","45[W/(m*K)]"}, cp={"1000","1000","cppanel(T)","500"},rho={jm26?"800":"480","330","240","7850"}, mod={"3e9","1e8","8e7","2e11"};
  int[][] dom=split?new int[][]{{1,2,3,4,5,6},{7,8},{9,10},{11,12}}:new int[][]{{1,2,3},{4},{5},{6}};
  for(int i=0;i<4;i++){String tag="mat"+(i+1);c.material().create(tag,"Common");var mat=c.material(tag);mat.label(matnames[i]);mat.selection().set(dom[i]);var pg=mat.propertyGroup("def");
   pg.set("thermalconductivity",ks[i]);pg.set("heatcapacity",cp[i]);pg.set("density",rho[i]);pg.set("youngsmodulus",mod[i]);pg.set("poissonsratio",i==3?"0.30":"0.20");pg.set("thermalexpansioncoefficient",i==3?"12e-6":"5e-6");}
  c.physics().create("ht","HeatTransfer","geom1");var ht=c.physics("ht");ht.feature("init1").set("Tinit","303.15[K]");
  ht.create("hot","TemperatureBoundary",1); ht.feature("hot").selection().set(split?new int[]{1,3}:new int[]{1});ht.feature("hot").set("T0",cycle?"Tcycle(t)":"1473.15[K]");
  ht.create("outside","HeatFluxBoundary",1);ht.feature("outside").selection().set(split?new int[]{31,32}:new int[]{19});ht.feature("outside").set("q0","-("+heatOut+")");
  ht.create("contacts","ThermalContact",1);var contact=ht.feature("contacts");contact.selection().set(split?new int[]{16,18,21,23,26,28}:new int[]{10,13,16});
  String[] choices=contact.getAllowedPropertyValues("ContactModel");String law=Arrays.stream(choices).filter(v->!v.equals("ConstrictionConductance")).findFirst().get();
  contact.set("ContactModel",law);contact.set("Specify","LayerConductance");contact.set("heq","500[W/(m^2*K)]");
  if(joint){ht.create("seamHeat","ThermalContact",1);var seam=ht.feature("seamHeat");seam.selection().set(4,9,14);seam.set("ContactModel",law);seam.set("Specify","LayerConductance");seam.set("heq","500[W/(m^2*K)]");}
  if(cycle){
   ht.prop("ShapeProperty").set("order_temperature","1");
   c.physics().create("solid","SolidMechanics","geom1");var solid=c.physics("solid");
   solid.prop("ShapeProperty").set("order_displacement","1");
   solid.prop("StructuralTransientBehavior").set("StructuralTransientBehavior","Quasistatic");
   solid.create("bottom","Roller",1);solid.feature("bottom").selection().set(split?new int[]{2,7,12,17,22,27}:new int[]{2,5,8,11,14,17});
   solid.create("pin","Fixed",0);solid.feature("pin").selection().set(1);
   if(joint){solid.create("ic","InteriorContact",1);solid.feature("ic").selection().set(4,9,14);}
   c.multiphysics().create("te","ThermalExpansion",2);var te=c.multiphysics("te");te.selection().all();te.set("Heat_physics","ht");te.set("Solid_physics","solid");te.set("IncludeTed",false);te.set("minput_strainreferencetemperature_src","userdef");te.set("minput_strainreferencetemperature","303.15[K]");
  }
  c.mesh().create("mesh1");var mesh=c.mesh("mesh1");mesh.create("map","Map");var map=mesh.feature("map");
  int[] nx={8,fine?96:47,8,fine?50:25,fine?50:25,2};
  for(int i=0;i<6;i++){String d="dx"+i; map.create(d,"Distribution");map.feature(d).selection().set(split?new int[]{2+5*i,4+5*i,5+5*i}:new int[]{2+3*i,3+3*i});map.feature(d).set("numelem",nx[i]);}
  map.create("dy","Distribution");map.feature("dy").selection().set(split?new int[]{1,3,6,8,11,13,16,18,21,23,26,28,31,32}:new int[]{1,4,7,10,13,16,19});map.feature("dy").set("numelem",(fine?36:24)/(split?2:1));mesh.run();
  m.study().create("std");String step=cycle?"time":"stat";m.study("std").create(step,cycle?"Transient":"Stationary");
  int dt=tight?60:120;
  if(cycle){var st=m.study("std").feature("time");st.set("tlist","range(0,"+dt+",62640)");st.set("rtol","0.0001");m.study("std").createAutoSequences("all");
   var time=m.sol("sol1").feature("t1");time.set("maxstepconstraintbdf","const");time.set("maxstepbdf",dt);time.set("tstepsbdf","strict");}
  m.study("std").run();
  String grp="pgT";m.result().create(grp,"PlotGroup2D");m.result(grp).label("Temperature (degC)");m.result(grp).create("surf","Surface");m.result(grp).feature("surf").set("expr","T");m.result(grp).feature("surf").set("unit","degC");
  if(cycle){m.result().create("pgS","PlotGroup2D");m.result("pgS").label("Maximum principal stress (MPa)");m.result("pgS").create("surf","Surface");m.result("pgS").feature("surf").set("expr","solid.sp1");m.result("pgS").feature("surf").set("unit","MPa");}
  m.save(DIRECTORY+CASE+".mph");
  var num=m.result().numerical();num.create("read","Interp");var ev=num.get("read");ev.set("expr",new String[]{"T","ht.tfluxx",heatOut,cycle?"solid.sp1":"0"});ev.setInterpolationCoordinates(new double[][]{{.00001,.09800001,.14800001,.1995,.000125},{.05,.05,.05,.05,.00208333333333333}});
  double[][][] a=ev.getData();double[] max=null;
  if(cycle){num.create("maxB","MaxSurface");var mx=num.get("maxB");mx.selection().set(dom[0]);mx.set("expr","solid.sp1");max=mx.getReal()[0];}
  double[][] rows=new double[a[0].length][8];for(int i=0;i<rows.length;i++){rows[i]=new double[]{cycle?i*dt:0,a[0][i][1]-273.15,a[0][i][2]-273.15,a[0][i][3]-273.15,a[2][i][3],a[1][i][0],cycle?a[3][i][4]/1e6:0,cycle?max[i]/1e6:0};}
  table(m,"probes",new String[]{"time_s","board_C","panel_C","shell_C","shell_out_Wm2","hot_flux_Wm2","brick_probe_MPa","brick_max_MPa"},rows);
  if(split){num.create("seamEval","Interp");var v=num.get("seamEval");v.set("expr",new String[]{"T","v","solid.sy","solid.sp1"});v.setInterpolationCoordinates(new double[][]{{.001,.001,.05,.05,.09800001,.09800001,.097,.097},{.05000001,.04999999,.05000001,.04999999,.049,.025,.049,.025}});var b=v.getData();
   double[][] sr=new double[b[0].length][8];for(int i=0;i<sr.length;i++){sr[i]=new double[]{i*dt,(b[1][i][0]-b[1][i][1])*1e6,(b[1][i][2]-b[1][i][3])*1e6,-b[2][i][3]/1e6,b[0][i][4]-273.15,b[0][i][5]-273.15,b[3][i][6]/1e6,b[3][i][7]/1e6};}
   table(m,"seam",new String[]{"time_s","gap_x1mm_um","gap_x50mm_um","compressive_normal_stress_x50mm_MPa","board_1mm_from_seam_C","board_25mm_from_seam_C","brick_1mm_from_tip_MPa","brick_25mm_from_seam_MPa"},sr);}
  if(joint && !fine){
   num.create("contactRead","Interp");
   var probe=num.get("contactRead");
   probe.set("edim",1);probe.selection().set(4,9,14);
   probe.setInterpolationCoordinates(new double[][]{{.001,.05,.097},{.05,.05,.05}});
   for(String field:new String[]{"Tn","gap"}){
    probe.set("expr","solid.ic."+field);
    double[][] val=probe.getData()[0];
    double[][] contactRows=new double[val.length][4];
    for(int i=0;i<val.length;i++){contactRows[i]=new double[]{i*dt,val[i][0],val[i][1],val[i][2]};}
    table(m,"solid_ic_"+field,new String[]{"time_s","x1mm_SI","x50mm_SI","x97mm_SI"},contactRows);
   }
  }
  m.save(DIRECTORY+CASE+".mph");
 }
}
