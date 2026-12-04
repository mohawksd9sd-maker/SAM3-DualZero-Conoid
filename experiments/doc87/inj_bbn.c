/* Doc 87 driver: SBBN (AlterBBN network) + hadronic injection from the stau NLSP.  Framework: Shawn Dykes.
   usage: inj_bbn.x tau nX0 Bh n p D T He3 HeDest pbar nbar pip pim Km */
#include "src/include.h"
extern int INJ_on; extern double INJ_tau, INJ_nX0, INJ_Bh, INJ_n, INJ_p, INJ_D, INJ_T, INJ_He3, INJ_HeDest,
    INJ_pbar, INJ_nbar, INJ_pip, INJ_pim, INJ_Km;
int main(int argc, char **argv)
{
    struct relicparam paramrelic; double ratioH[NNUC + 1];
    Init_cosmomodel(&paramrelic);
    Init_cosmomodel_param(27., 6.10e-10, 3.046, 0., 879.4, 0., 0., 0., &paramrelic);
    if (argc >= 15) {
        INJ_on = 1; INJ_tau = atof(argv[1]); INJ_nX0 = atof(argv[2]); INJ_Bh = atof(argv[3]);
        INJ_n = atof(argv[4]); INJ_p = atof(argv[5]); INJ_D = atof(argv[6]); INJ_T = atof(argv[7]);
        INJ_He3 = atof(argv[8]); INJ_HeDest = atof(argv[9]); INJ_pbar = atof(argv[10]); INJ_nbar = atof(argv[11]);
        INJ_pip = atof(argv[12]); INJ_pim = atof(argv[13]); INJ_Km = atof(argv[14]);
    }
    nucl(0, paramrelic, ratioH);
    printf("%.6e %.6e %.6e %.6e %.6e\n", ratioH[6], ratioH[3], ratioH[5], ratioH[8], ratioH[7]);
    return 0;
}
