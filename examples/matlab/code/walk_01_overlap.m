%% 1. Set up the session
root = setup_extremetracker();
style = walkthrough_style();

%% 2. Read the three daily masks
f = load(fullfile(root,'test','fixtures','overlap.mat'));
names = {'periodic','split','merge'};
selected = cellfun(@(name) find(strcmp(f.names,name),1),names);
masks = f.inputs(selected);
disp(size(masks{1}))

%% 3. Link daily patches by overlap
results = cell(1,3);
for k = 1:3
    [tr,audit] = mhwtrack(masks{k},f.lon,f.lat,1);
    assert(isequaln(tr,f.outputs{selected(k)}) && isequal(audit,f.audits{selected(k)}))
    results{k} = tr;
end
disp(cellfun(@numel,results))
disp(results{2}.split_day(:)')

%% 4. Plot the daily identities
ax = style.axes(3,3,1090,750);
titles = {'Seam','Split','Merge'}; days = [4 5 8];
colormap([1 1 1;.25 .41 .88;1 .55 0]);
for row = 1:3
    tracks = results{row}; lab = zeros(size(masks{row}));
    for k = 1:numel(tracks)
        tr = tracks(k);
        for j = 1:numel(tr.day)
            x = double(tr.xloc{j}(:)); y = double(tr.yloc{j}(:));
            ids = sub2ind(size(lab),x,y,repmat(double(tr.day(j)),size(x)));
            lab(ids) = k;
        end
    end
    assert(isequal(lab>0,logical(masks{row})))
    for col = 1:3
        d = days(col); axes(ax(row,col));
        imagesc(lab(:,:,d)'); axis xy; caxis([-.5 2.5]);
        xticks([1 4 8 12]); yticks([1 3 5 7]);
        if row<3, xticklabels({}); else, xlabel('Longitude index'); end
        if col>1, yticklabels({}); else, ylabel('Latitude index'); end
        style.panel(gca,3*(row-1)+col,sprintf('%s, day %d',titles{row},d));
    end
end
style.save(gcf,'01_overlap_evolution');

%% 5. Replace the split with a one-cell shift
mask = false(4,3,10);
mask(2,2,1:5) = true; mask(3,2,6:10) = true;
overlap = mhwtrack(mask,1:4,1:3,1);
direct = track_mhw_3d_connected(mask,'Connectivity',26);
assert(numel(overlap)==2 && numel(direct)==1)
ax = style.axes(2,2,760,610); names = {'Overlap','Direct'};
colormap([1 1 1;.25 .41 .88;1 .55 0]);
for row = 1:2
    for col = 1:2
        d = col+4; lab = double(mask(:,:,d));
        if row==1
            k = find(arrayfun(@(t) any(t.day==d),overlap)); lab = lab*k;
        end
        axes(ax(row,col)); imagesc(lab'); axis xy; caxis([-.5 2.5]);
        xticks(1:4); yticks(1:3);
        if row==1, xticklabels({}); else, xlabel('Longitude index'); end
        if col==2, yticklabels({}); else, ylabel('Latitude index'); end
        style.panel(gca,2*(row-1)+col,sprintf('%s, day %d',names{row},d));
    end
end
style.save(gcf,'01_method_difference');

%% 6. Prepare a numeric field safely
raw = reshape([NaN -.2 0 .7 Inf 2],3,2);
positive = isfinite(raw) & raw>0;
assert(nnz(positive)==2)
disp(positive)
