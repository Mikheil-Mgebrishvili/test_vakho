' Builds the estimation sample (ALFRED vintage 2009-12-22) from data\raw.
%root = @runpath
%raw = %root + "..\data\raw\"

close @wf
wfcreate(wf=gdp, page=q) q 1947q1 2009q3
for %s gdp gdpc1 gnp nicur cofc gdpdef
  %file = %raw + %s + ".csv"
  import %file @id @date(observation_date) @destid @date
  rename {%s}_20091222 {%s}
next

pagecreate(page=m) m 1854m12 2009m11
%file = %raw + "unrate.csv"
import %file @id @date(observation_date) @destid @date
rename unrate_20091222 unrate
%file = %raw + "usrec.csv"
import %file @id @date(observation_date) @destid @date

pageselect q
copy(c=a) m\unrate q\unrate
copy(c=x) m\usrec q\recession

smpl @all
' GDI = GDP - statistical discrepancy, with discrepancy = GNP - CFC - NI
series gdi = gdp - gnp + cofc + nicur
series rgdi = gdi / gdpdef
series gdp_e = 100*((gdpc1/gdpc1(-1))^4 - 1)
series gdp_i = 100*((rgdi/rgdi(-1))^4 - 1)
series d_unrate = unrate - unrate(-1)
smpl 1947q2 2009q3
series gdp_c
scalar phi0 = 1.1
scalar rho0 = 0.45
scalar lam0 = (1 - phi0*rho0)/(1 + phi0^2 - 2*phi0*rho0)
gdp_c = lam0*gdp_e + (1 - lam0)*gdp_i
