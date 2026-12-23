import java.util.*; import java.nio.file.*;
import net.sf.openrocket.rocketcomponent.*; import net.sf.openrocket.material.Material;
import net.sf.openrocket.motor.*; import net.sf.openrocket.document.*; import net.sf.openrocket.startup.Application;
import net.sf.openrocket.util.Coordinate; import net.sf.openrocket.rocketcomponent.position.*;
import net.sf.openrocket.aerodynamics.*; import net.sf.openrocket.logging.WarningSet; import net.sf.openrocket.masscalc.*;
public class Run {
 static Material mat(double d){return Material.newMaterial(Material.Type.BULK,"m"+d,d,true);}
 static MassComponent mass(double m,double x,BodyTube bt){MassComponent c=new MassComponent();c.setLength(0.004);c.setRadius(0.005);c.setComponentMass(m);c.setAxialMethod(AxialMethod.TOP);c.setAxialOffset(x-0.002);return c;}
 public static void main(String[] a) throws Exception {
  com.google.inject.Injector inj=com.google.inject.Guice.createInjector(new net.sf.openrocket.startup.GuiModule(),new net.sf.openrocket.plugin.PluginModule());
  Application.setInjector(inj);
  if(a.length>1){for(ExternalComponent.Finish f:ExternalComponent.Finish.values())System.out.println(f.name()+" "+f.getRoughnessSize());}
  List<String> ml=Files.readAllLines(Paths.get(a[0]+".motor")); String[] h=ml.get(0).split(" ");
  double mD=Double.parseDouble(h[0]),mL=Double.parseDouble(h[1]),mp=Double.parseDouble(h[2]),mt=Double.parseDouble(h[3]);
  int n=ml.size()-1; double[] t=new double[n],F=new double[n]; double[] I=new double[n];
  for(int i=0;i<n;i++){String[] s=ml.get(i+1).split(" ");t[i]=Double.parseDouble(s[0]);F[i]=Double.parseDouble(s[1]);if(i>0)I[i]=I[i-1]+.5*(F[i]+F[i-1])*(t[i]-t[i-1]);}
  Coordinate[] cg=new Coordinate[n];for(int i=0;i<n;i++)cg[i]=new Coordinate(mL/2,0,0,mt-mp*I[i]/I[n-1]);
  ThrustCurveMotor motor=new ThrustCurveMotor.Builder().setManufacturer(Manufacturer.getManufacturer("X")).setDesignation("X").setCommonName("X").setDescription("").setMotorType(Motor.Type.SINGLE).setStandardDelays(new double[]{}).setDiameter(mD).setLength(mL).setTimePoints(t).setThrustPoints(F).setCGPoints(cg).setDigest("x").setPropellantInfo("").setCaseInfo("").setInitialMass(mt).build();
  for(String line:Files.readAllLines(Paths.get(a[0]))){
   String[] s=line.split(",");double[] p=new double[s.length-1];for(int i=0;i<p.length;i++)p[i]=Double.parseDouble(s[i+1]);
   double di=p[0],tw=p[1],D=di+2*tw,tf=p[p.length-1],Ln=p[4]*D; boolean boat=p[18]>0&&D>p[18]+5e-4; double Lb=boat?p[19]:0;
   double rec=22e-6/(Math.PI*di*di/4),La=0.040,Lt=mL-0.005-Lb+La+rec+0.02+p[22];
   OpenRocketDocument doc=OpenRocketDocumentFactory.createNewRocket(); Rocket r=doc.getRocket(); AxialStage st=(AxialStage)r.getChild(0);
   ExternalComponent.Finish fin=null;double best=1e9;for(ExternalComponent.Finish f:ExternalComponent.Finish.values()){double e=Math.abs(Math.log((f.getRoughnessSize()+1e-9)/p[16]));if(e<best){best=e;fin=f;}}
   double pt=p[17];
   int k=(int)p[3];NoseCone nc=new NoseCone(k==0?Transition.Shape.CONICAL:k==1?Transition.Shape.OGIVE:k==2?Transition.Shape.ELLIPSOID:Transition.Shape.HAACK,Ln,D/2);
   if(k==1)nc.setShapeParameter(1);if(k==3)nc.setShapeParameter(0);
   nc.setThickness(p[5]);nc.setMaterial(mat(p[6]+pt/p[5]));nc.setFinish(fin);nc.setAftShoulderRadius(di/2);nc.setAftShoulderLength(0.02);nc.setAftShoulderThickness(p[5]);st.addChild(nc);
   BodyTube bt=new BodyTube(Lt,D/2,tw);bt.setMaterial(mat(p[2]+pt/tw));bt.setFinish(fin);st.addChild(bt);
   BodyTube mountHost=bt;
   if(boat){Transition tr=new Transition();tr.setForeRadius(D/2);tr.setAftRadius(p[18]/2);tr.setLength(Lb);tr.setThickness(tw);tr.setShapeType(Transition.Shape.CONICAL);tr.setMaterial(mat(p[2]+pt/tw));tr.setFinish(fin);st.addChild(tr);}
   TrapezoidFinSet fs=new TrapezoidFinSet();fs.setFinCount((int)p[7]);fs.setFinShape(p[8],p[9],p[11],p[10],tf);fs.setMaterial(mat(p[13]+2*pt/tf));fs.setFinish(fin);
   fs.setCrossSection(p[15]==0?FinSet.CrossSection.SQUARE:p[15]==1?FinSet.CrossSection.ROUNDED:FinSet.CrossSection.AIRFOIL);bt.addChild(fs);fs.setAxialMethod(AxialMethod.BOTTOM);fs.setAxialOffset(0);
   if(p[20]>0){LaunchLug l=new LaunchLug();l.setOuterRadius(.0025);l.setThickness(.0004);l.setLength(.030);l.setMaterial(mat(0.0004/(Math.PI*(.0025*.0025-.0021*.0021)*.03)));l.setFinish(fin);bt.addChild(l);l.setAxialMethod(AxialMethod.MIDDLE);l.setAxialOffset(0);}
   bt.addChild(mass(0.007,0.02+La+rec/2,bt));bt.addChild(mass(0.008,0.02+La/2,bt));bt.addChild(mass(0.0015,Lt-p[8]/2,bt));
   double xmTop=Lt+Lb+0.005-mL;
   if(di>mD+1e-3){double ring=2*Math.PI/4*(di*di-mD*mD)*0.0024*300;double mm=Math.PI*(mD+0.00073)*0.00033*mL*680+ring;bt.addChild(mass(mm,Lt+Lb-mL/2,bt));}
   if(p[21]>0){MassComponent b=mass(p[21],0.6*Ln,bt);nc.addChild(b);}
   InnerTube it=new InnerTube();it.setOuterRadius(mD/2+1e-5);it.setInnerRadius(mD/2);it.setLength(mL-0.005-(boat?Lb:0));it.setMaterial(mat(0.001));it.setMotorMount(true);bt.addChild(it);it.setAxialMethod(AxialMethod.BOTTOM);it.setAxialOffset(0);it.setMotorOverhang(0.005+(boat?Lb:0));
   FlightConfigurationId id=r.createFlightConfiguration(null).getFlightConfigurationID();
   MotorConfiguration mc=new MotorConfiguration(it,id);mc.setMotor(motor);mc.setEjectionDelay(Motor.PLUGGED_DELAY);it.setMotorConfig(mc,id);r.setSelectedConfiguration(id);
   Simulation sim=new Simulation(doc,r);sim.setFlightConfigurationId(id);
   var o=sim.getOptions();o.setLaunchRodLength(1.0);o.setLaunchRodAngle(0);o.setLaunchIntoWind(false);o.setWindSpeedAverage(0);o.setWindSpeedDeviation(0);o.setISAAtmosphere(true);o.setLaunchAltitude(0);o.setTimeStep(0.01);o.setLaunchLatitude(24.4);
   FlightConfiguration fc=r.getFlightConfiguration(id);
   FlightConditions c=new FlightConditions(fc);c.setMach(80/340.3);c.setAOA(0);
   AerodynamicForces af=new BarrowmanCalculator().getAerodynamicForces(fc,c,new WarningSet());
   Coordinate cgm=MassCalculator.calculateLaunch(fc).getCM();
   try{sim.simulate();var fd=sim.getSimulatedData();
   System.out.printf("RES,%s,%.2f,%.2f,%.3f,%.4f,%.4f,%.5f,%.2f%n",s[0],fd.getMaxAltitude(),fd.getMaxVelocity(),af.getCD(),af.getCP().x,cgm.x,cgm.weight,fd.getLaunchRodVelocity());}catch(Exception e){System.out.println("ERR "+s[0]+" "+e);}
  }
  System.exit(0);
 }}
