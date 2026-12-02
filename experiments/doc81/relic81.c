/* doc 81: thermal relic density of the bino LSP on our own SOFTSUSY SLHA spectra, micrOMEGAs 6.2.4 MSSM model.
   Standard radiation-dominated freeze-out (micrOMEGAs default: SM g_eff(T) tables, no entropy injection, no early
   matter era, T_R >> T_f).  Framework/questions: Shawn Dykes.
   Usage: ./relic81 file.slha   -> prints LSP, odd-sector masses, Omega h^2 for Beps=1 (no coannihilation),
   Beps=1e-6 fast=0 (full coannihilation), and the dominant channels. */
#include"../include/micromegas.h"
#include"../include/micromegas_aux.h"
#include"lib/pmodel.h"
int main(int argc,char**argv)
{ int err; char cdmName[10]; double Xf,Om0,Om1,Om2;
  ForceUG=0; useSLHAwidth=0;
  if(argc<2){printf("need SLHA file\n");return 1;}
  err=lesHinput(argv[1]); if(err){printf("lesHinput err=%d\n",err);return 2;}
  slhaWarnings(stdout);
  err=sortOddParticles(cdmName); if(err){printf("sortOdd err=%d %s\n",err,cdmName);return 3;}
  printf("LSP %s mass %.3f\n",cdmName,Mcdm);
  { char*nm[]={"~o1","~l1","~L1","~o2","~1+","~n3","~l2","~eL","~eR","~mL","~mR","~ne","~nm","~o3","~o4","~2+","~g",0};
    int i; for(i=0;nm[i];i++) printf("MASS %s %.3f\n",nm[i],pMass(nm[i])); }
  printf("Zn11..14 %.5f %.5f %.5f %.5f\n",findValW("Zn11"),findValW("Zn12"),findValW("Zn13"),findValW("Zn14"));
  Om0=darkOmega(&Xf,0,1.0,&err);  printf("OMEGA_NOCOANN Xf=%.4f Omega=%.6e err=%d\n",Xf,Om0,err);
  Om1=darkOmega(&Xf,1,1e-4,&err); printf("OMEGA_FAST Xf=%.4f Omega=%.6e err=%d\n",Xf,Om1,err);
  Om2=darkOmega(&Xf,0,1e-6,&err); printf("OMEGA_FULL Xf=%.4f Omega=%.6e err=%d\n",Xf,Om2,err);
  if(isfinite(Om2)) printChannels(Xf,0.01,1e-6,1,stdout);
  return 0;
}
