%% 1. Set up the session
root = setup_extremetracker();
style = walkthrough_style();

%% 2. Place two adjacent cells and a depth control
mask = false(8,6,4,4);
mask(1,3,1,1) = true;  % A
mask(8,4,2,2) = true;  % B
mask(8,4,4,2) = true;  % C
[i,j,z,t] = ind2sub(size(mask),find(mask));
disp([i j z t])

%% 3. Track the three cells
[tr,info] = track_mhw_4d_lonlat(mask,'MinDuration',1,'Verbose',false);
lab = zeros(size(mask));
for k = 1:numel(tr), lab(vertcat(tr(k).idx4{:})) = k; end
assert(numel(tr)==2 && lab(1,3,1,1)==lab(8,4,2,2))
assert(lab(8,4,4,2)~=lab(8,4,2,2))

%% 4. Plot the projection and two horizontal slices
ax = style.axes(1,3,1310,442,false,95);
colors = [.25 .41 .88;1 .55 0]; colormap([1 1 1;colors]);
axes(ax(1)); hold on
for k = 1:2
    q = lab(mask)==k; scatter(i(q),z(q),160,colors(k,:),'filled');
end
set(gca,'YDir','reverse'); grid on; xticks(1:8); yticks(1:4);
axis([.5 8.5 .5 4.5]); xlabel('Longitude index'); ylabel('Depth index');
style.panel(gca,1,'All days');
legend({'Event 1','Event 2'},'Location','southoutside','Orientation','horizontal');
for d = 1:2
    axes(ax(d+1)); imagesc(lab(:,:,d,d)'); axis xy; caxis([-.5 2.5]);
    xticks(1:8); yticks(1:6); xlabel('Longitude index');
    if d==1, ylabel('Latitude index'); else, yticklabels({}); end
    style.panel(gca,d+1,sprintf('Day %d, layer %d',d,d));
end
style.save(gcf,'03_regular_4d_connections');

%% 5. Repeat the check on eight stored masks
f = load(fullfile(root,'test','fixtures','lonlat4d.mat'));
counts = zeros(1,numel(f.masks));
for k = 1:numel(f.masks)
    actual = track_mhw_4d_lonlat(f.masks{k},'MinDuration',1,'Verbose',false);
    assert(isequaln(actual,f.tracks{k}))
    counts(k) = numel(actual);
end
ax = style.axes(1,1,720,385); bar(counts,'FaceColor',[.25 .41 .88]);
ylim([0 max(counts)+1]); xticks(1:numel(counts)); xlabel('Fixture index'); ylabel('Events');
style.panel(ax,0,'Event count by test case');
style.save(gcf,'03_regular_4d_fixture_counts');

%% 6. Map local slices to archive days
mapped = track_mhw_4d_lonlat(f.masks{1},'MinDuration',1,'Verbose',false,...
    'Time',f.time,'MaskSize',f.global_size,'AddIdx5Alias',true);
assert(isequaln(mapped,f.mapped))
disp(f.time(:)'); disp(mapped(1).day(:)')
