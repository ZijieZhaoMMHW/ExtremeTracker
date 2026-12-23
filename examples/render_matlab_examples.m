function files = render_matlab_examples(folder, topics)
%RENDER_MATLAB_EXAMPLES Save MATLAB walkthrough figures after setup_extremetracker.
% With no arguments, write all bundled examples to examples/output/matlab.
% Include topic 7 explicitly after fetching the optional Tasman Sea inputs.
if nargin<1 || isempty(folder)
    folder=fullfile(fileparts(mfilename('fullpath')),'output','matlab');
end
if nargin<2, topics=[1:6 8:17]; end
validateattributes(topics,{'numeric'},{'vector','integer','>=',1,'<=',17});
if ~isfolder(folder), mkdir(folder); end
jobs={
     1 '01_overlap'         @()example_overlap(true)
     2 '02_surface'         @()example_3d(true)
     3 '03_lonlat'          @()example_4d_lonlat(true)
     4 '04_llc'             @()example_4d_llc(true)
     5 '05_normalization'   @()example_normalization(true)
     6 '06_audit'           @()example_audit(true)
     7 '07_event'           @()example_tasman_spn(0,true)
     7 '07_field'           @()example_tasman_spn(1,true)
     8 '08_motion'          @()example_connected(true)
     9 '09_smoothing'       @()example_smoothing(true)
    10 '10_lonlat'          @()example_replay('lonlat',true)
    10 '10_llc'             @()example_replay('llc',true)
    11 '11_contacts'        @()example_contacts(true)
    12 '12_buffer'          @()example_buffer(true)
    13 '13_atlantic'        @()example_atlantic(true)
    14 '14_pacific'         @()example_pacific(true)
    15 '15_dateline'        @()example_volume('dateline',true)
    16 '16_llc'             @()example_volume('llc',true)
    17 '17_australia'       @()example_australia(true)
};
files={};
old=get(groot,'DefaultFigureVisible');
restore=onCleanup(@()set(groot,'DefaultFigureVisible',old));
set(groot,'DefaultFigureVisible','off');
for k=1:size(jobs,1)
    if ~ismember(jobs{k,1},topics), continue; end
    path=fullfile(folder,[jobs{k,2} '.png']);
    runExample=jobs{k,3};
    fprintf('Rendering %s\n',jobs{k,2});
    original=findall(groot,'Type','figure');
    runExample();
    fig=setdiff(findall(groot,'Type','figure'),original);
    assert(isscalar(fig),'Expected one new figure from %s.',jobs{k,2});
    cleanup=onCleanup(@()close(fig));
    drawnow;
    set(fig,'PaperPositionMode','auto');
    print(fig,path,'-dpng','-r125');
    files{end+1}=path; %#ok<AGROW>
    clear cleanup
end
end
