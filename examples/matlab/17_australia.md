# When does the Australian heatwave peak?

[MATLAB examples](README.md) · [Full MATLAB code](../example_australia.m) · [Julia notebook](../../notebooks/17_australia_era5.ipynb)

This atmospheric example starts with a published heatwave track and ERA5 daily 2 m air temperature anomalies from 4 to 16 January 2013. It illustrates how the same surface methods work over land.

Run the blocks in order from the repository root.

## Find the peak in a moving footprint

```matlab
setup_extremetracker
a = example_australia();
s = load(fullfile('data','cases','australia_2013.mat'));
dates = datetime(1982,1,1) + days(double(s.tracks.day)-1);
disp(dates(a.peak))
disp([a.peak a.r a.score(a.peak)])
```

![Air temperature anomalies and tracked outlines on 4, 7 and 16 January above the corresponding moving disks.](figures/17_australia.png)

The peak is **7 January**, day 4. For each day the code multiplies the temperature anomaly in each tracked cell by its area and sums the products in K km². This measure responds to both temperature and footprint size. The black outline follows the supplied track.

## Match the peak to a normalized stage

```matlab
tr = s.tracks;
j = a.peak;
ids = sub2ind(size(s.area_used),double(tr.xloc{j}(:)),double(tr.yloc{j}(:)));
field = double(s.data_anom(:,:,j));
assert(abs(sum(field(ids).*s.area_used(ids))-a.score(j))<1e-6)
assert(isequaln(a.stages,a.daily(:,:,1:3:13)))
assert(isequaln(a.stages(:,:,2),a.daily(:,:,j)))
```

Thirteen days span twelve intervals. The five stages sample days 1, 4, 7, 10 and 13 exactly. In this case the peak falls at one quarter of the lifetime. The lower panels extend to twice the lifetime radius **R = 1,988.34 km**. The dashed circle marks R. The 223 km interpolation buffer supplies source values outside the sampling disk.

[Source and ERA5 attribution](../../data/cases/README.md) · [Compare the Tasman Sea heatwave](07_tasman.md)
