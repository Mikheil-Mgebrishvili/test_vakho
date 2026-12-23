' Runs the whole replication. Open this file in EViews and press Run.
%root = @runpath
%p1 = %root + "01_data.prg"
%p2 = %root + "02_combination.prg"
%p3 = %root + "03_regimes.prg"
exec "{%p1}"
exec "{%p2}"
exec "{%p3}"
