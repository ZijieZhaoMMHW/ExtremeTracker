function files = render_matlab_examples(folder,topics)
%RENDER_MATLAB_EXAMPLES Run the same sections shown in the MATLAB guides.
% Default to bundled cases. Add topic 5 after fetching the Tasman Sea files.
here = fileparts(mfilename('fullpath'));
if nargin<1 || isempty(folder), folder = fullfile(here,'output','matlab'); end
available = 1:15;
if nargin<2, topics = available(available~=5); end
validateattributes(topics,{'numeric'},{'vector','integer'});
if ~all(ismember(topics,available))
    error('ExtremeTracker:UnknownTopic','Choose a walkthrough number from 01 to 15.');
end
if ~isfolder(folder), mkdir(folder); end
[ok,attr] = fileattrib(folder);
assert(ok && isscalar(attr) && attr.directory,'Expected one output directory.');
folder = attr.Name;
key = 'ExtremeTrackerOutput';
old = getappdata(groot,key);
visible = get(groot,'DefaultFigureVisible');
cleanup = onCleanup(@()restore(key,old,visible));
setappdata(groot,key,folder);
set(groot,'DefaultFigureVisible','off');
files = {};
for k = unique(topics(:)','stable')
    item = dir(fullfile(here,'matlab','code',sprintf('walk_%02d_*.m',k)));
    assert(isscalar(item),'Expected one walkthrough per topic.');
    fprintf('Running %s\n',item.name);
    script = fullfile(item.folder,item.name);
    run_one(script);
    names = regexp(fileread(script),'style\.save\(gcf,''(\w+)''\);','tokens');
    for i = 1:numel(names)
        output = fullfile(folder,[names{i}{1} '.png']);
        assert(isfile(output),'Missing figure %s.',output);
        files{end+1} = output; %#ok<AGROW>
    end
end
end

function run_one(script)
original = findall(groot,'Type','figure');
cleanup = onCleanup(@()close(setdiff(findall(groot,'Type','figure'),original)));
run(script);
end

function restore(key,old,visible)
set(groot,'DefaultFigureVisible',visible);
if isempty(old), rmappdata(groot,key); else, setappdata(groot,key,old); end
end
