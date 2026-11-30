### This script creates the necessary plots for the MET 480 Lab
### Christopher Phillips

# Import modules
from PIEM import wrapper
from plotter import model_plotter
import cartopy.crs as ccrs
from datetime import datetime, timedelta
import matplotlib.dates as mdates
import matplotlib.pyplot as pp
import numpy as np

### Map options ###

# HRRR
nbarbs = 90 # HRRR
extent = [-122, -67, 25, 47]

# GFS
#nbarbs = None # GFS
#extent = [-135, -60, 20, 55]

# Point of interest
point = (-99.3, 38.8) # (Lon, Lat) for marking a point
station = 'HYS'

# Time zone (hours from utc)
tz = -6

###################

# Save directory
sdir = '/home/christopher/class/met480/lab2026/snow_case2'

# Start and end dates for plotting
sdate = datetime(2016, 1, 21, 12)
edate = datetime(2016, 1, 21, 12)
asos_edate = edate+timedelta(hours=24) # Pull extra data due to API workings, and then limit on the plotting end.
increment = 24 # Time between maps (hours)

# Create the surface station plot
asos = wrapper.api(start_date=sdate, end_date=asos_edate, station=station, report_type=3, tmpc=False, tmpf=True, dwpf=True, dwpc=False, relh=True)
asos_dates = [datetime.strptime(vd, "%Y-%m-%d %H:%M")+timedelta(hours=tz) for vd in asos.obs['valid'].values]

fig, ax = pp.subplots(nrows=3, constrained_layout=True, figsize=(14,12))

# Temperature, dewpoint, and RH
ax[0].plot(asos_dates, asos.obs['tmpf'], color='firebrick', label='T')
ax[0].plot(asos_dates, asos.obs['dwpf'], color='forestgreen', label='Td')
ax[0].plot(asos_dates[0], -100, color='dodgerblue', linestyle='--', label='RH') # Ghost line for legend

ax_rh = ax[0].twinx()
ax_rh.plot(asos_dates, asos.obs['relh'], color='dodgerblue', linestyle='--')
ax_rh.set_ylim(0,100)

ax[0].set_xlim(sdate+timedelta(hours=tz), edate+timedelta(hours=tz))
ax[0].set_ylabel('Temperature (°F)', fontsize=14, fontweight='roman')
ax_rh.set_ylabel('RH (%)', fontsize=14, fontweight='roman')
ax[0].set_ylim(np.nanmin(asos.obs['dwpf'])-2, np.nanmax(asos.obs['tmpf'])+2)
ax[0].legend(ncols=3)
ax[0].grid()

# Wind
ax[1].plot(asos_dates, asos.obs['sknt'], color='black', label='SPD')
ax[1].plot(asos_dates[0], -10, color='dodgerblue', linestyle=':', label='DIR') # ghost line for legend

ax_dir = ax[1].twinx()
ax_dir.plot(asos_dates, asos.obs['drct'], color='dodgerblue', linestyle=':')

ax[1].set_xlim(sdate+timedelta(hours=tz), edate+timedelta(hours=tz))
ax[1].set_ylim(0, np.nanmax(asos.obs['sknt'])+1)
ax[1].set_ylabel('Wind Speed (kts)', fontsize=14, fontweight='roman')
ax[1].grid()
ax[1].legend(ncols=2)
ax_dir.set_ylabel('Direction', fontsize=14, fontweight='roman')
ax_dir.set_yticks([0, 45, 90, 135, 180, 225, 270, 315, 360])
ax_dir.set_yticklabels(['N', 'NE', 'E', 'SE', 'S', 'SW', 'W', 'NW', 'N'])

# Mean Sea Level Pressure
ax[2].plot(asos_dates, asos.obs['mslp'], color='black')
ax[2].grid()
ax[2].set_xlim(sdate+timedelta(hours=tz), edate+timedelta(hours=tz))
ax[2].set_ylabel('Pressure (mb)', fontsize=14, fontweight='roman')

# Figure title
ax[0].set_title(f'{station} {sdate.strftime("%Y-%m-%d")} through {edate.strftime("%Y-%m-%d")}', loc='left', ha='left', fontsize=14, fontweight='bold')

# Fix the dates on the axes
for a in ax[:2]:
    a.set_xticklabels([])

date_form = mdates.DateFormatter("%d %H:%M")
ax[2].xaxis.set_major_formatter(date_form)
ax[2].xaxis.set_major_locator(mdates.HourLocator(interval=3))
ax[2].set_xticklabels(ax[2].get_xticklabels(), rotation=30, fontsize=12)
ax[2].set_xlabel('Time (Local Standard)', fontsize=12, fontweight='roman')

pp.savefig(f'{sdir}/asos_timeseries_{station}.png')
pp.close()

# Loop over dates
date = sdate
while date <= edate:

    # Create the object
    model = model_plotter(date=date, source='HRRR')

    # Make the surface plot
    spath = f'{sdir}/surface_{date.strftime("%Y%m%d_%H%MUTC")}.jpg'
    model.surface_plot(spath=spath, nbarbs=nbarbs, projection=ccrs.LambertConformal(), latlon_extent=extent)

    # Make the ThetaE plot
    spath = f'{sdir}/thetaE_850hPa_{date.strftime("%Y%m%d_%H%MUTC")}.jpg'
    model.thetae_plot(850, spath=spath, nbarbs=nbarbs, projection=ccrs.LambertConformal(), latlon_extent=extent)

    # Make the 4 panel plot
    spath = f'{sdir}/four_panel_{date.strftime("%Y%m%d_%H%MUTC")}.jpg'
    model.four_panel(spath=spath, nbarbs=nbarbs, projection=ccrs.LambertConformal(), latlon_extent=extent)

    date = date+timedelta(hours=increment)