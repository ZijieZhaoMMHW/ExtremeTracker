function ax = example_axes(rows,cols,width,height,shared,gap)
% Compact, equal-size panels. Reserve space for a common scale on the right.
% All dimensions are relative to the figure, so resizing preserves alignment.
if nargin<5, shared=false; end
if nargin<6, gap=23; end
fig=figure('InvertHardcopy','off','Color','w','Units','pixels','Position',[60 80 width height]);
left=84/width; bottom=69/height; top=53/height;
right=(32+shared*85)/width;
dx=gap/width; dy=58/height;
w=(1-left-right-dx*(cols-1))/cols;
h=(1-bottom-top-dy*(rows-1))/rows;
ax=gobjects(rows,cols);
for r=1:rows
    for c=1:cols
        pos=[left+(c-1)*(w+dx) bottom+(rows-r)*(h+dy) w h];
        ax(r,c)=axes('Parent',fig,'Units','normalized','Position',pos);
    end
end
end
