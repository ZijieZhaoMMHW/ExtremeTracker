function validate_overlap_llc(root,destination)
% Exhaust every native seam with independent expected memberships.
% Passing a destination writes the compact Julia reference there.
if nargin<1, root=fileparts(fileparts(fileparts(mfilename('fullpath')))); end
if nargin<2, destination=''; end
addpath(root); setup_extremetracker();
g=load(fullfile(root,'data','llc_grid','seams.mat'));
oracle=readmatrix(fullfile(root,'data','llc_grid','spherical_vertex_pairs.csv'));
edges=double(g.seamEdges);
assert(isequal(sortrows(sort(edges,2)),sortrows(sort(oracle,2))));
shared=ismember(sort(edges,2),sort(double(g.sharedEdges),2),'rows');
assert(nnz(shared)==2314 && nnz(~shared)==4596);
assert(isequal(sortrows(sort(edges(~shared,:),2)),sortrows(sort(double(g.cornerEdges),2))));
f=load(fullfile(root,'test','fixtures','boundaries.mat'));
offsets=double(f.offsets); batches=double(f.batches);
assert(size(offsets,1)==13 && max(batches)==16 && numel(batches)==6910);
nh=90*90*13; dims=[90 90 13 3 3]; stride=3*nh;
config=struct('dims',dims(1:4),'edges',edges,'shared',shared);
% Per-input track IDs retain the exact MATLAB ordering in each isolated batch.
% Given days and sorted cell indices they also specify every day and count.
pair_ids=zeros(size(edges,1),2,size(offsets,1),'uint16');
pass_ids=zeros(size(edges,1),4,3,'uint16');
for k=1:size(offsets,1)
    dz=offsets(k,1); dt=offsets(k,2);
    join=dt==0 && abs(dz)<=1;
    for b=1:max(batches)
        rows=find(batches==b);
        p=edges(rows,:);
        a=p(:,1)+nh*(max(0,-dz)+3*max(0,-dt));
        c=p(:,2)+nh*(max(0,dz)+3*max(0,dt));
        mask=false(dims); mask([a;c])=true;
        [tracks,info]=track_mhw_4d_overlap_llc(mask,edges,'MinVoxels',1,'MinDuration',1);
        values=owners(tracks,info,[a c],stride);
        assert(numel(tracks)==numel(a)*(2-join));
        assert(all((values(:,1)==values(:,2))==join));
        assert(numel(unique(values(:)))==numel(tracks));
        pair_ids(rows,:,k)=values;
        if ~join, continue; end
        % Repair permits a simultaneous depth step at shared edges only.
        parts=llc_overlap_groups([a;c],config,true);
        expected=dz==0 | shared(rows);
        labels=zeros(stride,1,'uint32');
        for j=1:numel(parts), labels(parts{j})=j; end
        assert(all((labels(a)==labels(c))==expected));
        assert(numel(parts)==2*numel(rows)-nnz(expected));
        % Positive temporal control. A -> A+B -> B includes exact overlap.
        q=[a,a+stride,c+stride,c+2*stride];
        mask=false(dims); mask(q(:))=true;
        [tr,stats]=track_mhw_4d_overlap_llc(mask,edges,'MinVoxels',1,'MinDuration',3);
        values=owners(tr,stats,q,stride);
        assert(numel(tr)==numel(rows) && all(all(values==values(:,1))));
        pass_ids(rows,:,dz+2)=values;
    end
    fprintf('dz=%+d dt=%+d verified %d pairs, join=%d\n',dz,dt,numel(batches),join);
end
fprintf('Verified 89830 pair cases, 20730 crossings over three days and 20730 repair contacts.\n');
% Tile numbers alone do not imply adjacency. Gaps break tracks.
a=45+90*44; mask=false(dims); mask([a,a+8100])=true;
assert(numel(track_mhw_4d_overlap_llc(mask,'MinVoxels',1,'MinDuration',1))==2);
mask=false(90,90,13,1,2); mask(a)=true; mask(a+nh)=true;
tr=track_mhw_4d_overlap_llc(mask,'MinVoxels',1,'MinDuration',1,'Time',[5 7],...
    'MaskSize',[90 90 13 1 7]);
assert(numel(tr)==2 && tr(1).idx5{1}==a+4*nh && tr(2).idx5{1}==a+6*nh);
% Adjacent tiles 3 and 11 have rotated coordinate axes.
r=1+90*44+8100*2; s=46+90*89+8100*10;
assert(ismember([r,s],edges,'rows'));
mask=false(90,90,13,1,7);
mask(3:4,45,3,1,:)=true;
mask(46,87:88,11,1,:)=true;
mask(1:2,45,3,1,4)=true;
mask(46,89:90,11,1,4)=true;
[bridge,stats]=track_mhw_4d_overlap_llc(mask,'MinVoxels',1);
bridge_daily=stats.daily;
assert(numel(bridge)==2 && isequal(bridge_daily(4,:),[8,8,2,0,1]));
assert(isequal(double(bridge(1).idx5{4}),r+(0:3)'+nh*3));
assert(isequal(double(bridge(2).idx5{4}),s-90*(3:-1:0)'+nh*3));
assert(all(bridge(1).day==(1:7)') && all(bridge(2).day==(1:7)'));
% The size floor is applied after seam union.
mask=false(90,90,13); mask([r s])=true;
tr=track_mhw_4d_overlap_llc(mask,'MinVoxels',2,'MinDuration',1);
assert(numel(tr)==1 && tr.nvoxels==2);
assert(isempty(track_mhw_4d_overlap_llc(mask,zeros(0,2),'MinVoxels',2,'MinDuration',1)));
% Archived 12-day crossing with 429 occupied records, independently of labels.
arch=load(fullfile(root,'test','fixtures','event_llc.mat'));
a=false(double(arch.dims(:)')); a(arch.indices)=true;
[yes,ia]=track_mhw_4d_overlap_llc(a,'MinVoxels',1);
[no,ib]=track_mhw_4d_overlap_llc(a,zeros(0,2),'MinVoxels',1);
archive=struct('joined',yes,'isolated',no,'daily',ia.daily,'isolated_daily',ib.daily);
assert(isscalar(yes) && numel(yes.day)==12 && isequal(footprint(yes),double(arch.indices(:))));
assert(isequal(sort(arrayfun(@(v) sum(v.nvoxels),no(:))),[89;340]));
assert(isequal(footprint(no),double(arch.indices(:))));
fprintf('Archive: 429 records over 12 days. With seams 1 track, without seams 2 tracks (89 and 340).\n');
% The full horizontal grid of the 25-day excerpt is retained.
field=load(fullfile(root,'data','cases','llc.mat'));
mask=false(double(field.dims)); mask(field.indices)=true;
[all_sizes,info]=track_mhw_4d_overlap_llc(mask,'MinVoxels',1);
[filtered,finfo]=track_mhw_4d_overlap_llc(mask);
[no_seams,ninfo]=track_mhw_4d_overlap_llc(mask,zeros(0,2),'MinVoxels',1);
daily=info.daily; filtered_daily=finfo.daily; plain_daily=ninfo.daily;
assert(numel(all_sizes)==7 && numel(no_seams)==8 && numel(filtered)==1);
assert(isequal(footprint(all_sizes),double(field.indices(:))));
assert(isequal(footprint(no_seams),double(field.indices(:))));
assert(numel(footprint(filtered))==2131);
fprintf('Native field, all sizes: %d tracks, %d records. Default: %d track(s), %d records. No seams: %d tracks.\n',...
    numel(all_sizes),numel(footprint(all_sizes)),numel(filtered),numel(footprint(filtered)),numel(no_seams));
if ~isempty(destination)
    save(destination,'pair_ids','pass_ids','bridge','bridge_daily','all_sizes','filtered',...
        'no_seams','daily','filtered_daily','plain_daily','archive','-v7');
end
end

function out=footprint(tr)
blocks=arrayfun(@(x) vertcat(x.idx5{:}),tr,'UniformOutput',false);
out=sort(double(vertcat(blocks{:})));
end

function values=owners(tr,info,input,stride)
% Audit every day, voxel count, index and label without relying on ID order.
assert(sum(info.daily(:,1))==numel(input) && isequal(info.daily(:,1),info.daily(:,2)));
indices=zeros(numel(input),1); who=zeros(size(indices),'uint16');
pos=0;
for j=1:numel(tr)
    rec=tr(j);
    assert(isequal(double(rec.nvoxels),cellfun(@numel,rec.idx5)));
    assert(all(diff(rec.day)==1));
    for h=1:numel(rec.day)
        cells=double(rec.idx5{h});
        assert(all(floor((cells-1)/stride)+1==double(rec.day(h))) && all(diff(cells)>0));
        span=pos+(1:numel(cells));
        indices(span)=cells; who(span)=j;
        pos=pos+numel(cells);
    end
end
assert(pos==numel(input));
[ordered,idx]=sort(indices);
[expected,loc]=sort(input(:));
assert(isequal(ordered,expected) && all(diff(ordered)>0));
values=zeros(size(input),'uint16'); values(loc)=who(idx);
assert(all(values(:)>0));
end
