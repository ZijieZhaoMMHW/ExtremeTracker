# 06 · Where did the missing cell-days go?

[MATLAB index](README.md) · [Run the full script](code/walk_06_audit.m) · [Julia notebook](../../notebooks/06_validation_performance.ipynb)

Audit the 61-day Pacific record before and after the duration filter. Then check three sets of saved tracks and separate recorded performance measurements from a local timing exercise.

Run the steps in order from the repository root. Each figure uses the arrays computed above it.

## 1. Set up the session

Load the package and the plotting defaults. The style settings control fonts, panel spacing and colors.

```matlab
root = setup_extremetracker();
style = walkthrough_style();
```

## 2. Read the Pacific mask and isolate the edges

Add two inactive longitude columns. Use one cell as the minimum patch size so every active position enters the ownership check.

```matlab
f = load(fullfile(root,'data','cases','pacific.mat'));
lon = [f.lon(1)-0.5 f.lon f.lon(end)+0.5];
mask = false(numel(lon),numel(f.lat),size(f.mask,3));
mask(2:end-1,:,:) = f.mask;
disp(nnz(mask))
```

## 3. Compare assigned and retained cells

Columns 1 and 2 count eligible and assigned cells before filtering. Columns 3–6 count duplicate, missing and outside assignments. Column 7 counts active tracks. Sum the daily sizes of the returned tracks separately to measure the effect of the five-day minimum.

```matlab
[tracks,audit] = mhwtrack(mask,lon,f.lat,1);
assert(all(audit(:,1)==audit(:,2)) && ~any(any(audit(:,3:6))))
assert(isequal(audit(:,1),reshape(sum(sum(mask,1),2),[],1)))
retained = zeros(size(mask,3),1);
for k = 1:numel(tracks)
    tr = tracks(k);
    for j = 1:numel(tr.day)
        d = tr.day(j); retained(d) = retained(d)+numel(tr.xloc{j});
    end
end
removed = audit(:,1)-retained;
ref = load(fullfile(root,'test','fixtures','case_pacific.mat'),'audit');
assert(isequal(audit,ref.audit) && all(removed>=0) && sum(removed)==61)
disp([nnz(mask) sum(retained) sum(removed)])
```

## 4. Plot the effect of the duration filter

Of 199,131 assigned cell-days, 199,070 remain. The orange bars sum to 61 cell-days in short tracks. The vertical scales differ so the small daily losses are visible.

```matlab
ax = style.axes(1,2,1140,425,false,98);
axes(ax(1)); plot(audit(:,1),'LineWidth',2.3); grid on
ylabel('Grid cells'); style.panel(gca,1,'Assigned before filtering');
axes(ax(2)); bar(removed,1,'FaceColor',[.85 .325 .098]); grid on
ylabel('Grid cells'); style.panel(gca,2,'Removed by duration');
set(ax,'XLim',[.5 61.5],'XTick',[1 16 32 47 61],...
    'XTickLabel',{'1 May','16 May','1 Jun','16 Jun','30 Jun'});
style.save(gcf,'06_pacific_audit');
```

![Plot the effect of the duration filter](figures/06_pacific_audit.png)

## 5. Recompute the reference cases

Check all track fields for overlap, regular 4-D and tiled 4-D masks. A matching total alone would miss an incorrectly assigned cell. Count a case only after its assertions pass. The three bars should reach 19, 8 and 5 cases.

```matlab
a = load(fullfile(root,'test','fixtures','overlap.mat'));
b = load(fullfile(root,'test','fixtures','lonlat4d.mat'));
c = load(fullfile(root,'test','fixtures','llc4d.mat'));
verified = [0 0 0]; args = {'MinDuration',1,'Verbose',false};
for k = 1:numel(a.inputs)
    tr = mhwtrack(a.inputs{k},a.lon,a.lat,1);
    assert(isequaln(tr,a.outputs{k}))
    verified(1) = verified(1)+1;
end
for k = 1:numel(b.masks)
    tr = track_mhw_4d_lonlat(b.masks{k},args{:});
    assert(isequaln(tr,b.tracks{k}))
    verified(2) = verified(2)+1;
end
for k = 1:numel(c.masks)
    tr = track_mhw_4d_llc(c.masks{k},c.seamEdges,args{:});
    assert(isequaln(tr,c.tracks{k}))
    verified(3) = verified(3)+1;
end
ax = style.axes(1,1,780,400);
b = bar(verified,'FaceColor','flat');
b.CData = [.25 .41 .88;1 .55 0;.18 .55 .34];
xticklabels({'Overlap 3D','Regular 4D','LLC 4D'}); ylabel('Passed cases');
style.panel(ax,0,'Exact matches with stored tracks');
style.save(gcf,'06_validation_cases');
```

![Recompute the reference cases](figures/06_validation_cases.png)

## 6. Read the recorded 731-day timings

Use the bundled validation report for the full surface calculation with a four-cell minimum. Both implementations returned 4,277 tracks. The recorded times reflect different processor architectures and environments. They cannot establish a general speed ratio.

```matlab
textReport = fileread(fullfile(root,'validation','reports','real_metrics.txt'));
keys = {'seconds','matlab_seconds','tracks_julia','tracks_matlab'};
values = zeros(1,4);
for k = 1:4
    match = regexp(textReport,['(?m)^' keys{k} ' = ([0-9.]+)'],'tokens','once');
    values(k) = str2double(match{1});
end
assert(all(values(3:4)==4277) && contains(textReport,'strict_fields_equal = true'))
ax = style.axes(1,2,1100,395,false,118);
titles = {'Full record runtime','Retained tracks'}; units = {'Seconds','Events'};
for j = 1:2
    axes(ax(j)); z = values(2*j-1:2*j); b = bar(z,'FaceColor','flat');
    b.CData = [.25 .41 .88;1 .55 0]; ylim([0 1.22*max(z)]);
    text(1:2,z+.04*max(z),string(round(z,2)),'HorizontalAlignment','center','FontSize',15);
    set(gca,'TickLabelInterpreter','none'); xticklabels({'Julia ARM64','MATLAB x86_64'}); ylabel(units{j});
    style.panel(gca,j,titles{j});
end
style.save(gcf,'06_recorded_real_performance');
```

![Read the recorded 731-day timings](figures/06_recorded_real_performance.png)

## 7. Time the same two 4-D reconstructions locally

Use the archived masks from examples 15 and 16. Warm up each function, then time a second call with the mask already in memory. The first panel varies by machine and language. The second panel must show three and four events. These workloads differ in shape and storage.

```matlab
names = {'dateline','llc'}; masks = cell(1,2);
for j = 1:2
    f = load(fullfile(root,'data','cases',[names{j} '.mat']));
    masks{j} = false(double(f.dims)); masks{j}(f.indices) = true;
end
seams = load_seam_edges();
jobs = {@()track_mhw_4d_lonlat(masks{1},'Verbose',false),...
        @()track_mhw_4d_llc(masks{2},seams,'Verbose',false)};
counts = zeros(1,2); ms = zeros(1,2);
for j = 1:2
    jobs{j}();
    start = tic; tr = jobs{j}(); ms(j) = 1000*toc(start);
    counts(j) = numel(tr);
end
assert(isequal(counts,[3 4]))
ax = style.axes(1,2,1080,395,false,110);
titles = {'Local runtime','Recovered events'}; units = {'Milliseconds','Events'};
fields = {ms,counts};
for j = 1:2
    axes(ax(j)); b = bar(fields{j},'FaceColor','flat');
    b.CData = [.25 .41 .88;.18 .55 .34]; ylim([0 1.1*max(fields{j})]);
    xticklabels({'Regular 4D','LLC90'}); ylabel(units{j});
    style.panel(gca,j,titles{j});
end
style.save(gcf,'06_current_4d_performance');
```

![Time the same two 4-D reconstructions locally](figures/06_current_4d_performance.png)

## What to look for

The Pacific discrepancy appears only after duration filtering. Counts and membership are reproducible checks. Elapsed time is a local measurement. The full test suite and standalone benchmarks are documented in the validation and performance guides.
