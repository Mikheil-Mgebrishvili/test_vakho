' Figures 1-7 and the statistics quoted in the text. Run 01_data.prg first.
%root = @runpath
%out = %root + "output\"
shell(h) cmd /c mkdir "{%out}"

pageselect q
smpl 1947q2 2009q3

' ---- text statistics
table(30,3) stats
stats(1,1) = "statistic"
stats(1,2) = "paper"
stats(1,3) = "replication"
!r = 1

subroutine addstat(string %name, scalar !paper, scalar !value)
  !r = !r + 1
  stats(!r,1) = %name
  stats(!r,2) = !paper
  stats(!r,3) = !value
endsub

series diff = gdp_e - gdp_i
!cov = @covs(gdp_e, gdp_i)
!num = !cov - 0.5*(@vars(gdp_e) + @vars(gdp_i))
call addstat("std(GDP_E - GDP_I)", 1.93, @stdev(diff))
call addstat("std(GDP_E)", 4.2, @stdev(gdp_e))
call addstat("std(GDP_I)", 4.2, @stdev(gdp_i))
call addstat("numerator N, eq. 8", -1.87, !num)
call addstat("denominator D, eq. 8", -0.61, 0.45*1.1 - 0.5*(1 + 1.1^2))
call addstat("lambda*, rho=0", 0.45, 1/(1 + 1.1^2))
call addstat("lambda*, benchmark", 0.41, lam0)

vector(4) rhos
rhos.fill 0, 0.45, 0.6, 0.7
vector(4) pe
pe.fill 1.43, 1.92, 2.25, 2.60
vector(4) pin
pin.fill 1.30, 1.75, 2.05, 2.36
for !j = 1 to 4
  !si = @sqrt(!num/(rhos(!j)*1.1 - 0.5*(1 + 1.1^2)))
  %lab = @str(rhos(!j))
  call addstat("sigma_E, rho=" + %lab, pe(!j), 1.1*!si)
  call addstat("sigma_I, rho=" + %lab, pin(!j), !si)
next

smpl 1948q2 2009q3
equation eq_e.ls gdp_e c d_unrate
equation eq_i.ls gdp_i c d_unrate
call addstat("R2 on d(unemployment), GDP_E", 0.50, eq_e.@r2)
call addstat("residual std, GDP_E", 2.95, eq_e.@se)
call addstat("R2 on d(unemployment), GDP_I", 0.50, eq_i.@r2)
call addstat("residual std, GDP_I", 2.81, eq_i.@se)
%f = %out + "text_statistics"
stats.save(t=csv) "{%f}"
show stats

' ---- Figure 7
smpl 1947q2 2009q3
group g7 gdp_c gdp_e
freeze(fig7a) g7.line
smpl 2006q1 2009q3
freeze(fig7b) g7.line
smpl 1947q2 2009q3
graph fig7.merge fig7a fig7b
fig7.align(1,1,1)
%f = %out + "fig7.png"
fig7.save(t=png, dpi=150) "{%f}"

' ---- Figures 1-6 on a plotting grid
pagecreate(page=grid) u 200
series phi = 0.75 + 0.70*(@obsnum - 1)/199
series lam = (@obsnum - 1)/199
series rho = 0.30 + 0.30*(@obsnum - 1)/199

subroutine savefig(string %g)
  %f = %out + %g + ".png"
  {%g}.save(t=png, dpi=150) "{%f}"
endsub

series lstar = 1/(1 + phi^2)
group g1 phi lstar
freeze(fig1) g1.xyline
fig1.draw(line, left) 0.5
call savefig("fig1")

series v0 = lam^2 + (1 - lam)^2/1.1^2
group g2 lam v0
freeze(fig2) g2.xyline
call savefig("fig2")

series v45 = lam^2 + (1 - lam)^2/1.1^2 + 2*lam*(1 - lam)*0.45/1.1
group g6 lam v45
freeze(fig6) g6.xyline
call savefig("fig6")

vector(4) rv
rv.fill 0, 0.3, 0.45, 0.6
vector(4) pv
pv.fill 0.95, 1.05, 1.15, 1.25
for !j = 1 to 4
  !a = rv(!j)
  series l3_{!j} = (1 - phi*!a)/(1 + phi^2 - 2*phi*!a)
  group g3_{!j} phi l3_{!j}
  freeze(f3_{!j}) g3_{!j}.xyline
  f3_{!j}.draw(line, left) 0.5
  f3_{!j}.addtext(t) rho = {!a}
  !b = pv(!j)
  series l4_{!j} = (1 - !b*rho)/(1 + !b^2 - 2*!b*rho)
  group g4_{!j} rho l4_{!j}
  freeze(f4_{!j}) g4_{!j}.xyline
  f4_{!j}.draw(line, left) 0.5
  f4_{!j}.addtext(t) phi = {!b}
next
graph fig3.merge f3_1 f3_2 f3_3 f3_4
call savefig("fig3")
graph fig4.merge f4_1 f4_2 f4_3 f4_4
call savefig("fig4")

' Figure 5: EViews has no 3-D surface, so lambda* vs phi is drawn for several rho
for !j = 1 to 5
  !a = 0.1 + 0.1*!j
  series l5_{!j} = (1 - phi*!a)/(1 + phi^2 - 2*phi*!a)
  l5_{!j}.displayname rho = {!a}
next
group g5 phi l5_1 l5_2 l5_3 l5_4 l5_5
freeze(fig5) g5.xyline
call savefig("fig5")
pageselect q
