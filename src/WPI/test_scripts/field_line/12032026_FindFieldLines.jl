using Dates

t = DateTime("2007-02-15T03:29:40")
ref = LTPReference(:tromso)

pdyn = 2.0
dst = -18       # https://www.ngdc.noaa.gov/stp/space-weather/geomagnetic-data/INDICES/DST/dst2007.txt
byimf = -2.0
bzimf = -1.0

conditions = StormConditions(t, ref, pdyn, dst, byimf, bzimf)
magnetic_field = TsyganenkoMagneticField(conditions)

fieldline = StationFieldLine(magnetic_field, ref, t)
