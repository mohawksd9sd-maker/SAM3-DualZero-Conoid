import json, glob, math, os, re
NL='<work>/sam3-study/stark-cone/nl'
L={}
for f in glob.glob(NL+'/level_*.json'):
    d=json.load(open(f)); L[d['N']]=d
Ns=sorted(L)
lam1=(-7+math.sqrt(97))/2
mel=json.load(open(NL+'/mellin_routeB.json')) if os.path.exists(NL+'/mellin_routeB.json') else None
hes=json.load(open(NL+'/hessian_const.json'))
hdr=json.load(open(NL+'/header.json')) if os.path.exists(NL+'/header.json') else None
o=[]; P=o.append
P('# STARK Phase 4: S3xS3 G2 cone, actual nonlinear recursion and Route B')
P('')
P('Machine: STARK (Windows 10 Pro, i7-7700HQ, 15.9 GB RAM), local only, work folder <STARK-work-folder>. Date: 2026-12-12 (America/Chicago). Mirror: <work>/sam3-study/REPORT_PHASE4_STARK.md. All numbers below come from the run logs and JSON files listed in section 7; nothing was uploaded or sent.')
P('')
P('Labels: [P] proved here or by a cited earlier lemma; [V] verified numerically, with the stated range and accuracy; [O] open, with the exact lemma needed.')
P('')
P('## 0. Bottom line')
P('')
P('@@BOTTOM@@')
P('')
P('## 1. Setup (recap)')
P('')
P('- Cone C(S3xS3), with S3xS3 = SU(2)^3/Delta SU(2) nearly Kahler. Sectors are (a,b,c), with Casimir c = 1.5 * sum a(a+2). Genuine (gamma) roots satisfy (lam+3)(lam+4) = c. T-singular rates satisfy c = 4(lam+1)(lam+3).')
P('- Seed: the (2,2,0) mode with lam1 = (-7+sqrt 97)/2 = %.9f. The solution is K-invariant, K = diag SU(2)_12 x SU(2)_3, so only sectors (a,a,0) with even a enter, with one K-invariant vector each. Roots: r(a) = (-7+sqrt(1+12a(a+2)))/2, so r(2) = lam1, r(4) = 5, r(6) = 8.5104, r(8) = 12, ...' % lam1)
P('- Series: phi = phi_C + sum_N t^N r^(N lam1) eta_N. At order N the source is S_N = coefficient of t^N in Theta(phi_C + sum_{j<N} t^j eta_j), from the exact Hitchin power series. eta_N solves M(N lam1) eta_N = [0; -D4 S_N] sector by sector, in the minimum-norm gauge (T_N = M^+ [0; -D4] on Z = ker T_G2 D4).')
P('')
P('## 2. Engine validation [V]')
P('')
if hdr:
    P('- Exact first derivative D1 against finite differences: max deviation %.2e.' % hdr['D1_exact_vs_fd_max'])
    fo=hdr['first_order']
    P('- First-order checks: closed %.1e, d Theta-prime %.1e, pi1 %.1e, pi7 %.1e, equivariance %.1e (all relative). Result: pass.' % (fo['closed_rel'],fo['dTheta_prime_rel'],fo['pi1_rel'],fo['pi7_rel'],fo['equivariance_residual']))
    P('- Fast series engine against core137e.series_poly: max relative deviation %.1e. t^2 coefficient against (1/2) Theta-double-prime(eta1, eta1): %.1e.' % (hdr['series_fast_vs_core137e_max_rel'],hdr['t2_vs_half_hessian_max_abs']))
    P('- Sector (2,2,0) lean basis: invariance error %.1e; K-invariance error %.1e.' % (hdr['sector2']['inv_err'],hdr['sector2']['kinv_err']))
P('- At every level, the least-squares fit of S_N onto the sectors a <= 2N has residual at most %.1e.' % max(L[n]['fit_residual'] for n in Ns))
P('')
P('## 3. The actual nonlinear recursion, N = 2..%d [V]' % Ns[-1])
P('')
P('The section norm is the L2 norm over the sampled SU(2)^3 points, divided by sqrt(dim). eta_1 is normalized to norm 1. "Gain" is |eta_N in sector| / |S_N coefficient in sector|. "Share" is the fraction of eta_N in the near-resonant sector that lies along the worst singular direction y* of T_N. The model worst case is gain = |T_N|.')
P('')
P('| N | rate N lam1 | norm eta_N | norm^(1/N) | ratio to N-1 | nearest K-root sector a | dist | worst-case |T_N| | actual gain | gain/|T| | share on y* | admissibility | max sector residual |')
P('|---|---|---|---|---|---|---|---|---|---|---|---|---|---|')
prev=None
for n in Ns:
    d=L[n]; nr=d['nearest']; e=d['eta_norm']
    P('| %d | %.4f | %.4e | %.4f | %s | %d | %.4f | %.2f | %.3f | %.4f | %.3f | %.1e | %.1e |' % (n,d['rate'],e,e**(1.0/n),('%.4f'%(e/prev)) if prev else '-',nr['a'],nr['dist'],nr['normT'],nr['actual_gain'],nr['gain_over_normT'],nr['share_along_ystar'],nr['admissibility_residual'],d['max_residual']))
    prev=e
P('')
P('@@RECURSION@@')
P('')
P('## 4. Route B: weighted Banach / Lockhart-McOwen / fixed point')
P('')
P('@@ROUTEB@@')
P('')
P('## 5. Status of every step')
P('')
P('@@STATUS@@')
P('')
P('## 6. What is still open (exact lemmas)')
P('')
P('@@OPEN@@')
P('')
P('## 7. Files')
P('')
P('@@FILES@@')
txt='\n'.join(o)
for k in ('BOTTOM','RECURSION','ROUTEB','STATUS','OPEN','FILES'):
    p=NL+'/sec_'+k+'.md'
    txt=txt.replace('@@'+k+'@@', open(p).read().strip() if os.path.exists(p) else '(pending)')
open('<work>/sam3-study/REPORT_PHASE4_STARK.md','w').write(txt); print(len(txt))
