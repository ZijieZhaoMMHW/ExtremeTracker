function root = setup_extremetracker()
% Add the canonical implementations, validation drivers and examples.
root = fileparts(mfilename('fullpath'));
dirs = dir(fullfile(root,'functions','*','matlab'));
for k = 1:numel(dirs)
    if dirs(k).isdir
        addpath(fullfile(dirs(k).folder,dirs(k).name));
    end
end
addpath(fullfile(root,'validation','matlab'),fullfile(root,'examples'));
end
