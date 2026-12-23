# 12 · How much of the sampling disk has data?

[MATLAB index](README.md) · [Run the full script](code/walk_12_buffer.m) · [Julia notebook](../../notebooks/12_spn_dateline.ipynb)

The three-day synthetic footprint runs from 358°E to 1°E. Longitude must be unwrapped around the occupied cells before averaging. The input field has no physical units.

Run the steps in order from the repository root. Each figure uses the arrays computed above it.

## 1. Set up the session

Load the package and the plotting defaults. The style settings control fonts, panel spacing and colors.

```matlab
root = setup_extremetracker();
style = walkthrough_style();
```

## 2. Read the synthetic track and field

Use the stored index pairs and coordinate vectors in their original order.

```matlab
f = load(fullfile(root,'test','fixtures','spn_options.mat'));
tracks = f.tr; lon = f.lon; lat = f.lat; data = f.data;
```

## 3. Change the source region and keep the sampling radius fixed

Call `spn` at a resolution of 27 with and without a 225 km interpolation buffer. The lifetime radius is 208.14 km. Both runs sample to 1.2 R, or 249.77 km, without spatial extrapolation.

```matlab
[r0,~,plain,x0,y0] = spn(tracks,lon,lat,data,1,1.2,27,'none',0);
[r,daily,wide,x,y] = spn(tracks,lon,lat,data,1,1.2,27,'none',225);
assert(r==r0 && isequal(x,x0) && isequal(y,y0))
assert(isequaln(wide,f.normalized))
assert(isequaln(wide(:,:,1),daily{1}(:,:,1)) && isequaln(wide(:,:,5),daily{1}(:,:,end)))
disp([nnz(isfinite(plain)) nnz(isfinite(wide))])
```

## 4. Compare the start, midpoint and end

Plot finite samples at the returned polar coordinates. An uncolored location has no interpolation support. Use the same scale for both rows.

```matlab
ax = style.axes(2,3,1070,750,true);
fields = {plain,wide}; buffer = [0 225]; colormap(style.balance);
for row = 1:2
    for col = 1:3
        z = fields{row}(:,:,2*col-1); ok = isfinite(z);
        axes(ax(row,col)); scatter(x(ok),y(ok),24,z(ok),'filled');
        axis equal; axis([-1.05 1.05 -1.05 1.05]); caxis([-1 1]);
        xticks(-1:1); yticks(-1:1);
        if row==2, xlabel('x / disk radius'); else, xticklabels({}); end
        if col==1, ylabel('y / disk radius'); else, yticklabels({}); end
        style.panel(gca,3*(row-1)+col,sprintf('%d km, t = %g',buffer(row),(col-1)/2));
    end
end
style.scale(ax,'Field value');
style.save(gcf,'12_spn_dateline');
```

![Compare the start, midpoint and end](figures/12_spn_dateline.png)

## What to look for

Across all five stages the finite sample count rises from 2,503 to 3,237. The 734 additional samples come from a wider search for source data. The disk itself stays the same size.
