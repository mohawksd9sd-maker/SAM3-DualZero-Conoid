"""Doc 87 (2a): hadron yields of the stau's hadronic channels, from PYTHIA 8.318 (pythia8mc wheel) [D, generator].
 * q qbar systems of invariant mass Q: e+e- -> gamma*/Z -> q qbar (u d s c b, t above threshold) at sqrt(s) = Q,
   default Monash tune; final-state n, nbar, p, pbar, pi+-, K+-, K_L counted (pi+-, K+-, K_L, n kept stable, as in the
   plasma before they interact), neutron kinetic-energy spectrum in the q qbar rest frame.  The flavour mix uses the
   gamma*/Z e+e- couplings rather than the B-field couplings (small effect on hadron counts) [C].
 * tau decays: e+e- -> tau+ tau- at sqrt(s) = 2 E_tau; per tau: mesons and the visible hadronic energy fraction.
Framework/questions: Shawn Dykes."""
import json, math, os, sys
import numpy as np
import pythia8mc as p8
HERE = os.path.dirname(os.path.abspath(__file__))
QS = [2.0, 3.0, 5.0, 10.0, 20.0, 50.0, 91.19, 200.0, 500.0, 1000.0, 2000.0, 3600.0]
EBINS = np.geomspace(1e-3, 4e3, 61)      # neutron kinetic energy bins [GeV]


def make(ecm, tau=False, seed=1):
    py = p8.Pythia("", False)
    for s in ["Beams:idA = 11", "Beams:idB = -11", "Beams:eCM = %g" % ecm, "WeakSingleBoson:ffbar2gmZ = on",
              "PDF:lepton = off", "23:mMin = 1.0", "PhaseSpace:mHatMin = 1.0", "23:onMode = off", ("23:onIfAny = 15" if tau else "23:onIfAny = 1 2 3 4 5 6"),
              "Next:numberCount = 0", "Next:numberShowEvent = 0", "Next:numberShowInfo = 0",
              "Next:numberShowProcess = 0", "Init:showChangedSettings = off", "Init:showProcesses = off",
              "Init:showChangedParticleData = off", "Print:quiet = on", "Random:setSeed = on", "Random:seed = %d" % seed,
              "SpaceShower:QEDshowerByL = off", "PartonLevel:ISR = off", "130:mayDecay = off", "211:mayDecay = off",
              "321:mayDecay = off", "2112:mayDecay = off", "13:mayDecay = off"]:
        py.readString(s)
    py.init()
    return py


IDS = {"n": 2112, "nbar": -2112, "p": 2212, "pbar": -2212, "pi+": 211, "pi-": -211, "K+": 321, "K-": -321, "KL": 130}


def run_qq(Q, nev):
    py = make(Q, seed=int(Q * 10) + 7)
    cnt = {k: 0.0 for k in IDS}; hist = np.zeros(len(EBINS) - 1); n_ok = 0; Ehad = 0.0
    for _ in range(nev):
        if not py.next():
            continue
        n_ok += 1
        for j in range(py.event.size()):
            pt = py.event[j]
            if not pt.isFinal():
                continue
            i = pt.id()
            for k, v in IDS.items():
                if i == v:
                    cnt[k] += 1
            if abs(i) == 2112:
                hist += np.histogram([max(pt.e() - pt.m(), 1.01e-3)], EBINS)[0]
    return {k: v / n_ok for k, v in cnt.items()}, (hist / n_ok).tolist()


def run_tau(Etau, nev):
    py = make(2 * Etau, tau=True, seed=99)
    cnt = {k: 0.0 for k in IDS}; fh = 0.0; fnu = 0.0; n_ok = 0
    for _ in range(nev):
        if not py.next():
            continue
        n_ok += 1
        for j in range(py.event.size()):
            pt = py.event[j]
            if not pt.isFinal():
                continue
            i = pt.id()
            for k, v in IDS.items():
                if i == v:
                    cnt[k] += 1
            if pt.isHadron():
                fh += pt.e()
            if abs(i) in (12, 14, 16):
                fnu += pt.e()
    # two taus per event
    return {k: v / (2 * n_ok) for k, v in cnt.items()}, fh / (n_ok * 2 * Etau), fnu / (n_ok * 2 * Etau)


if __name__ == "__main__":
    out = dict(Q=QS, ebins=EBINS.tolist(), qq=[], tau={})
    for Q in QS:
        nev = 3000 if Q < 600 else 1000
        c, h = run_qq(Q, nev)
        out["qq"].append(dict(Q=Q, nev=nev, mult=c, nspec=h))
        print("Q=%7.1f" % Q, {k: round(v, 3) for k, v in c.items()}, flush=True)
    for Et in (436.0, 1900.0):
        c, fh, fnu = run_tau(Et, 3000)
        out["tau"][str(Et)] = dict(mult=c, f_hadronic_energy=fh, f_neutrino_energy=fnu)
        print("tau E=%g" % Et, {k: round(v, 3) for k, v in c.items()}, "E_had/E_tau=%.3f E_nu/E_tau=%.3f" % (fh, fnu), flush=True)
    json.dump(out, open(os.path.join(HERE, "results_pythia87.json"), "w"), indent=1)
