/* doc 88: low-energy observables on our own SOFTSUSY SLHA spectra (micrOMEGAs 6.2.4 MSSM routines, no relic):
   b->s gamma (NLO + SM NNLO rescaling inside bsgnlo), Bs->mu mu, Delta a_mu (SUSY), Delta rho, B->tau nu.
   Framework/questions: Shawn Dykes. */
#include"../include/micromegas.h"
#include"../include/micromegas_aux.h"
#include"lib/pmodel.h"
int main(int argc,char**argv)
{ int err; char cdmName[10]; double SMbsg;
  ForceUG=0; useSLHAwidth=0;
  if(argc<2){printf("need SLHA file\n");return 1;}
  err=lesHinput(argv[1]); if(err){printf("lesHinput err=%d\n",err);return 2;}
  err=sortOddParticles(cdmName); if(err){printf("sortOdd err=%d %s\n",err,cdmName);return 3;}
  printf("LSP %s mass %.3f\n",cdmName,Mcdm);
  printf("BSG %.6e SMBSG %.6e\n",bsgnlo_(&SMbsg),SMbsg);
  printf("BSMUMU %.6e\n",bsmumu_());
  printf("GMUON %.6e\n",gmuon_());
  printf("DRHO %.6e\n",deltarho_());
  printf("BTAUNU %.6e\n",btaunu_());
  return 0;
}
