function style = walkthrough_style()
% Display helpers shared by the runnable walkthroughs. No data processing.
style.axes = @example_axes;
style.panel = @example_panel;
style.scale = @example_scale;
palettes = fullfile(fileparts(mfilename('fullpath')),'matlab','palettes');
style.balance = readmatrix(fullfile(palettes,'balance.csv'));
style.thermal = readmatrix(fullfile(palettes,'thermal.csv'));
style.viridis = readmatrix(fullfile(palettes,'viridis.csv'));
style.colors = [20 117 110;208 96 50;57 91 154;191 69 116;113 86 159;188 137 27;...
    95 133 52;0 154 179;128 53 53;9 104 154;238 147 69;41 125 96;...
    155 114 189;206 71 99;131 174 71;65 56 136;0 134 148;171 106 54;99 121 151]/255;
style.save = @save_panel;
end

function save_panel(fig,name)
folder = getappdata(groot,'ExtremeTrackerOutput');
if isempty(folder)
    folder = fullfile(fileparts(mfilename('fullpath')),'output','matlab');
end
if ~isfolder(folder), mkdir(folder); end
set(fig,'PaperPositionMode','auto');
drawnow;
print(fig,fullfile(folder,[name '.png']),'-dpng','-r125');
end
