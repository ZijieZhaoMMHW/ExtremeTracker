function cases = example_overlap(show_plot)
% Follow the identities of two small patches before and after contact.
if nargin<1, show_plot=true; end
file=fullfile(fileparts(mfilename('fullpath')),'..','test','fixtures','overlap.mat');
f=load(file);
names={'periodic','split','merge'};
titles={'Seam','Split','Merge'};
days=[4 5 8];
if show_plot, ax=example_axes(3,3,1090,750); end
for r=1:numel(names)
    id=find(strcmp(f.names,names{r}),1);
    mask=f.inputs{id};
    [tracks,audit]=mhwtrack(mask,f.lon,f.lat,1);
    assert(isequaln(tracks,f.outputs{id}) && isequal(audit,f.audits{id}));
    labels=zeros(size(mask));
    for k=1:numel(tracks)
        tr=tracks(k);
        for j=1:numel(tr.day)
            cells=sub2ind(size(mask),double(tr.xloc{j}(:)),double(tr.yloc{j}(:)),...
                repmat(double(tr.day(j)),numel(tr.xloc{j}),1));
            assert(all(labels(cells)==0));
            labels(cells)=k;
        end
    end
    assert(isequal(labels>0,logical(mask)));
    cases.(names{r})=tracks;
    if ~show_plot, continue; end
    for c=1:numel(days)
        axes(ax(r,c));
        imagesc(labels(:,:,days(c))'); axis xy; caxis([-.5 2.5]);
        colormap(gca,[1 1 1;0 .447 .741;.85 .325 .098]);
        xticks([1 4 8 12]); yticks([1 3 5 7]);
        if r<3, xticklabels({}); else, xlabel('Longitude index'); end
        if c>1, yticklabels({}); else, ylabel('Latitude index'); end
        example_panel(gca,(r-1)*3+c,sprintf('%s, day %d',titles{r},days(c)));
    end
end
assert(numel(cases.periodic)==1 && numel(cases.split)==1 && numel(cases.merge)==2);
end
