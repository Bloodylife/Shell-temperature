import com.comsol.model.*;
import com.comsol.model.util.*;
public class PatchStress {
 public static void main(String[] args) throws Exception {
  String root="PROJECT_ROOT/";
  for(String tag:new String[]{"JM23_cycle_joint","JM23_cycle_joint_fine"}){
   Model m=ModelUtil.load("M",root+"Furnace_COMSOL/runs/"+tag+".mph");
   var ns=m.result().numerical(); ns.create("area","Interp"); var r=ns.get("area");
   r.set("expr","solid.sp1"); r.set("unit","MPa");
   for(int n:new int[]{4,8,16,32}){
    double[][] xy=new double[2][n*n];
    for(int j=0;j<n;j++)for(int i=0;i<n;i++){xy[0][i+n*j]=.094+.002*(i+.5)/n;xy[1][i+n*j]=.047+.002*(j+.5)/n;}
    r.setInterpolationCoordinates(xy);
    double[][] field=r.getData()[0];double[][] out=new double[field.length][2];
    for(int t=0;t<field.length;t++){out[t][0]=120*t;for(double s:field[t])out[t][1]+=s/(n*n);}
    String key="patch"+n;m.result().table().create(key,"Table");var tab=m.result().table(key);tab.setColumnHeaders(new String[]{"time_s","mean_sp1_MPa"});tab.setTableData(out);tab.save(root+"Furnace_Revision/analysis/"+tag+"_patch"+n+".csv");
   }
   ModelUtil.remove("M");
  }
 }
}

