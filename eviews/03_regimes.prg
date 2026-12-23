' Appendix A: Markov-switching AR(1), Metropolis-within-Gibbs. Run 01_data.prg first.
' Table 1 and Figures 8-9. Slow in EViews: try !draws = 2000 first.
' Regimes: 1 = high, 2 = low (mean and volatility).
' theta = (mu_H, mu_L, sig_H, sig_L, beta), p = (p_muH, p_muL, p_sH, p_sL)
' Filter state k = 1..8 is (m_t, m_{t-1}, v_t).
%root = @runpath
%out = %root + "output\"
shell(h) cmd /c mkdir "{%out}"

!draws = 100000
!burn = 10000
!thin = 50
rndseed 12345

pageselect q
smpl 1947q2 2009q3
!T = @obssmpl
!n = !T - 1
sample s_est 1947q3 2009q3

vector(8) sm_m
vector(8) sm_l
vector(8) sm_v
for !k = 1 to 8
  sm_m(!k) = 1 + @floor((!k-1)/4)
  sm_l(!k) = 1 + @mod(@floor((!k-1)/2), 2)
  sm_v(!k) = 1 + @mod(!k-1, 2)
next

' transition matrix (ptran) and initial distribution (init) from p
subroutine setsystem(vector p)
  matrix(2,2) pmm
  matrix(2,2) pvv
  pmm(1,1) = p(1)
  pmm(1,2) = 1 - p(1)
  pmm(2,1) = 1 - p(2)
  pmm(2,2) = p(2)
  pvv(1,1) = p(3)
  pvv(1,2) = 1 - p(3)
  pvv(2,1) = 1 - p(4)
  pvv(2,2) = p(4)
  vector(2) em
  vector(2) ev
  em(1) = (1 - p(2))/(2 - p(1) - p(2))
  em(2) = 1 - em(1)
  ev(1) = (1 - p(4))/(2 - p(3) - p(4))
  ev(2) = 1 - ev(1)
  matrix(8,8) ptran
  vector(8) pinit
  for !a = 1 to 8
    pinit(!a) = em(sm_l(!a))*pmm(sm_l(!a), sm_m(!a))*ev(sm_v(!a))
    for !b = 1 to 8
      if sm_l(!b) = sm_m(!a) then
        ptran(!a,!b) = pmm(sm_m(!a), sm_m(!b))*pvv(sm_v(!a), sm_v(!b))
      else
        ptran(!a,!b) = 0
      endif
    next
  next
  matrix ptranT = @transpose(ptran)
endsub

' n x 8 log densities (without the 2*pi constant) from theta
subroutine logdens(vector th, matrix ld)
  matrix(!n, 8) ld
  for !a = 1 to 8
    !mu = th(sm_m(!a))
    !ml = th(sm_l(!a))
    !sd = th(2 + sm_v(!a))
    vector evec = (ycur - !mu) - th(5)*(ylag - !ml)
    vector col = -0.5*@epow(evec/!sd, 2) - @log(!sd)
    colplace(ld, col, !a)
  next
endsub

' Hamilton filter; fills filt and fpred (8 x n) and loglik
subroutine hamilton(matrix ld)
  matrix densT = @transpose(@exp(ld))
  matrix(8, !n) filt
  matrix(8, !n) fpred
  scalar loglik = -0.5*!n*@log(2*@acos(-1))
  vector prior = pinit
  for !t = 1 to !n
    colplace(fpred, prior, !t)
    vector dcol = @columnextract(densT, !t)
    vector joint = @emult(prior, dcol)
    !c = @sum(joint)
    loglik = loglik + @log(!c)
    vector fcol = joint/!c
    colplace(filt, fcol, !t)
    prior = ptranT*fcol
  next
endsub

' Carter-Kohn backward sampling of states into st
subroutine drawstates
  vector(!n) st
  for !t = !n to 1 step -1
    vector w = @columnextract(filt, !t)
    if !t < !n then
      vector tc = @columnextract(ptran, st(!t+1))
      w = @emult(w, tc)
    endif
    !target = @rnd*@sum(w)
    !acc = w(1)
    !k = 1
    while !acc < !target and !k < 8
      !k = !k + 1
      !acc = !acc + w(!k)
    wend
    st(!t) = !k
  next
endsub

subroutine condll(matrix ld, scalar out)
  out = 0
  for !t = 1 to !n
    out = out + ld(!t, st(!t))
  next
endsub

subroutine lprior(vector th, scalar out)
  !gap = th(1) - th(2)
  if !gap <= 0 or th(3) <= 0 or th(4) <= 0 then
    out = -1e10
  else
    out = -th(2)^2 + 3*@log(!gap) - 2*!gap
    out = out - 3*@log(th(3)) - 4/th(3)^2 - 3*@log(th(4)) - 1/th(4)^2
    if !ar = 1 then
      out = out - th(5)^2/2
    endif
  endif
endsub

matrix ldm
matrix ldcur
matrix ldnew
vector zz
vector zmode

' log posterior in natural parameters z = (theta(1..k), p(1..4))
subroutine lpost(scalar out, vector z)
  vector(5) th0
  for !a = 1 to !kk
    th0(!a) = z(!a)
  next
  vector(4) p0
  !bad = 0
  for !a = 1 to 4
    p0(!a) = z(!kk + !a)
    if p0(!a) <= 0.01 or p0(!a) >= 0.99 then
      !bad = 1
    endif
  next
  scalar lpr
  call lprior(th0, lpr)
  if !bad = 1 or lpr <= -1e10 then
    out = -1e10
  else
    call setsystem(p0)
    call logdens(th0, ldm)
    call hamilton(ldm)
    out = loglik + lpr
    for !a = 1 to 4
      out = out + 24*@log(p0(!a)) + 4*@log(1 - p0(!a))
    next
  endif
endsub

' unconstrained x -> natural z, then evaluate (used by optimize)
subroutine tonatural(vector x, vector z)
  vector(!kk+4) z
  z(2) = x(2)
  z(1) = x(2) + @exp(x(1))
  z(3) = @exp(x(3))
  z(4) = @exp(x(4))
  if !ar = 1 then
    z(5) = x(5)
  endif
  for !a = 1 to 4
    z(!kk+!a) = 1/(1 + @exp(-x(!kk+!a)))
  next
endsub

subroutine objective(scalar obj, vector x)
  call tonatural(x, zz)
  call lpost(obj, zz)
endsub

subroutine runmcmc(series y, string tag)
  smpl 1947q2 2009q3
  vector yall
  stom(y, yall)
  vector ycur = @subextract(yall, 2, 1, !T, 1)
  vector ylag = @subextract(yall, 1, 1, !T-1, 1)
  !kk = 4 + !ar

  ' posterior mode
  vector(!kk+4) x
  x(1) = @log(2.5)
  x(2) = 1.0
  x(3) = @log(4.8)
  x(4) = @log(1.9)
  if !ar = 1 then
    x(5) = 0.3
  endif
  x(!kk+1) = 2.2
  x(!kk+2) = 1.4
  x(!kk+3) = 2.2
  x(!kk+4) = 2.2
  scalar obj
  optimize(max, m=2000, c=1e-8) objective(obj, x)
  call tonatural(x, zmode)

  ' numerical Hessian at the mode
  !nz = !kk + 4
  !h = 0.001
  matrix(!nz, !nz) hess
  for !i = 1 to !nz
    for !j = !i to !nz
      scalar fsum = 0
      for !si = -1 to 1 step 2
        for !sj = -1 to 1 step 2
          vector zt = zmode
          zt(!i) = zt(!i) + !si*!h
          zt(!j) = zt(!j) + !sj*!h
          scalar fv
          call lpost(fv, zt)
          fsum = fsum + !si*!sj*fv
        next
      next
      hess(!i,!j) = fsum/(4*!h^2)
      hess(!j,!i) = hess(!i,!j)
    next
  next
  matrix vcv = @inverse(-1*hess)
  matrix omega = @subextract(vcv, 1, 1, !kk, !kk)
  matrix chol = @cholesky(omega)

  vector(5) theta
  for !i = 1 to !kk
    theta(!i) = zmode(!i)
  next
  vector(4) pr
  for !i = 1 to 4
    pr(!i) = zmode(!kk + !i)
  next

  !nkeep = @floor((!draws - 1)/!thin) + 1
  matrix(!draws, 9) draws_{tag}
  matrix(!n, !nkeep) plow
  matrix(!n, !nkeep) pvol
  !scale = 0.5
  !window = 0
  !accepted = 0
  !keep = 0
  call logdens(theta, ldcur)

  for !it = 1 to !burn + !draws
    if @mod(!it, 500) = 0 then
      statusline {tag}: iteration {!it}
    endif
    ' 1. states
    call setsystem(pr)
    call hamilton(ldcur)
    call drawstates

    ' 2. transition probabilities (Beta proposal, MH for the initial state)
    matrix(2,2) cm
    matrix(2,2) cv
    cm = 0
    cv = 0
    !prev = sm_l(st(1))
    !m1 = !prev
    !v1 = sm_v(st(1))
    for !t = 1 to !n
      !cur = sm_m(st(!t))
      cm(!prev, !cur) = cm(!prev, !cur) + 1
      !prev = !cur
      if !t > 1 then
        !a = sm_v(st(!t-1))
        !b = sm_v(st(!t))
        cv(!a, !b) = cv(!a, !b) + 1
      endif
    next
    !new1 = @rbeta(25 + cm(1,1), 5 + cm(1,2))
    !new2 = @rbeta(25 + cm(2,2), 5 + cm(2,1))
    !hn = (1 - !new2)/(2 - !new1 - !new2)
    !ho = (1 - pr(2))/(2 - pr(1) - pr(2))
    !ratio = @recode(!m1 = 1, !hn/!ho, (1 - !hn)/(1 - !ho))
    if @rnd < !ratio then
      pr(1) = !new1
      pr(2) = !new2
    endif
    !new1 = @rbeta(25 + cv(1,1), 5 + cv(1,2))
    !new2 = @rbeta(25 + cv(2,2), 5 + cv(2,1))
    !hn = (1 - !new2)/(2 - !new1 - !new2)
    !ho = (1 - pr(4))/(2 - pr(3) - pr(4))
    !ratio = @recode(!v1 = 1, !hn/!ho, (1 - !hn)/(1 - !ho))
    if @rnd < !ratio then
      pr(3) = !new1
      pr(4) = !new2
    endif

    ' 3. theta: random-walk Metropolis
    vector(!kk) eps
    for !i = 1 to !kk
      eps(!i) = @nrnd
    next
    vector mstep = chol*eps
    vector prop = theta
    for !i = 1 to !kk
      prop(!i) = theta(!i) + !scale*mstep(!i)
    next
    scalar lpnew
    call lprior(prop, lpnew)
    if lpnew > -1e10 then
      scalar lpold
      scalar llnew
      scalar llold
      call lprior(theta, lpold)
      call logdens(prop, ldnew)
      call condll(ldnew, llnew)
      call condll(ldcur, llold)
      if @log(@rnd) < lpnew + llnew - lpold - llold then
        theta = prop
        ldcur = ldnew
        !window = !window + 1
        if !it > !burn then
          !accepted = !accepted + 1
        endif
      endif
    endif

    if !it <= !burn then
      if @mod(!it, 200) = 0 then
        !scale = !scale*@exp(!window/200 - 0.4)
        !window = 0
      endif
    else
      !d = !it - !burn
      for !i = 1 to 5
        draws_{tag}(!d, !i) = theta(!i)
      next
      for !i = 1 to 4
        draws_{tag}(!d, 5 + !i) = pr(!i)
      next
      if @mod(!d - 1, !thin) = 0 then
        !keep = !keep + 1
        call setsystem(pr)
        call hamilton(ldcur)
        vector smo = @columnextract(filt, !n)
        for !t = !n to 1 step -1
          if !t < !n then
            vector pnext = @columnextract(fpred, !t+1)
            vector rat = @ediv(smo, pnext)
            vector back = ptran*rat
            vector fnow = @columnextract(filt, !t)
            smo = @emult(fnow, back)
          endif
          plow(!t, !keep) = smo(5) + smo(6) + smo(7) + smo(8)
          pvol(!t, !keep) = smo(1) + smo(3) + smo(5) + smo(7)
        next
      endif
    endif
  next
  scalar accept_{tag} = !accepted/!draws

  ' 5%, 50%, 95% of the smoothed probabilities
  for %kind low vol
    for !q = 1 to 3
      !qv = @recode(!q = 1, 0.05, @recode(!q = 2, 0.5, 0.95))
      vector(!n) qvec
      for !t = 1 to !n
        vector rowv = @transpose(@rowextract(p{%kind}, !t))
        qvec(!t) = @quantile(rowv, !qv)
      next
      series {%kind}{!q}_{tag}
      mtos(qvec, {%kind}{!q}_{tag}, s_est)
    next
  next
endsub

!ar = 1
call runmcmc(gdp_e, "e")
call runmcmc(gdp_c, "c")
!ar = 0
call runmcmc(gdp_e, "eiid")
call runmcmc(gdp_c, "ciid")

' ---- Table 1
table(40,6) table1
table1(1,1) = "series"
table1(1,2) = "parameter"
table1(1,3) = "median"
table1(1,4) = "p05"
table1(1,5) = "p95"
%names = "mu_H mu_L sigma_H sigma_L beta p_muH p_muL p_sigmaH p_sigmaL"
!r = 1
for %tag e c eiid ciid
  for !j = 1 to 9
    if !j <> 5 or @right(%tag, 3) <> "iid" then
      !r = !r + 1
      vector colv = @columnextract(draws_{%tag}, !j)
      table1(!r,1) = %tag
      table1(!r,2) = @word(%names, !j)
      table1(!r,3) = @quantile(colv, 0.5)
      table1(!r,4) = @quantile(colv, 0.05)
      table1(!r,5) = @quantile(colv, 0.95)
    endif
  next
next
%f = %out + "table1"
table1.save(t=csv) "{%f}"
show table1

' ---- Figures 8, 9 and the iid check
subroutine regimefig(string gname, string slist)
  smpl s_est
  group gr_{gname} {slist}
  freeze({gname}) gr_{gname}.line
  %start = ""
  for !t = 2 to !T
    if @elem(recession, @otod(!t)) = 1 then
      if %start = "" then
        %start = @otod(!t)
      endif
      %end = @otod(!t)
    else
      if %start <> "" then
        {gname}.draw(shade, bottom) {%start} {%end}
        %start = ""
      endif
    endif
  next
  if %start <> "" then
    {gname}.draw(shade, bottom) {%start} {%end}
  endif
  %f = %out + gname + ".png"
  {gname}.save(t=png, dpi=150) "{%f}"
endsub

call regimefig("fig8", "low1_c low2_c low3_c low2_e")
call regimefig("fig9", "vol1_c vol2_c vol3_c vol2_e")
call regimefig("fig8_iid", "low1_ciid low2_ciid low3_ciid low2_eiid")
smpl 1947q2 2009q3
%f = %root + "output\gdp_replication"
wfsave "{%f}"
