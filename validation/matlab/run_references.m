function run_references(full_data)
% Run from the repository root after setup_extremetracker.
% run_references(false) refreshes compact reference fixtures.
if nargin==0, full_data=false; end
root=fileparts(fileparts(fileparts(mfilename('fullpath'))));
addpath(root); setup_extremetracker();
generate_reference(root);
case_references();
direct_reference(root);
spn_options_reference(root);
event_reference(root);
validate_boundaries(root);
validate_overlap_llc(root,fullfile(root,'test','fixtures','overlap_llc.mat'));
real_spn_reference(root);
if full_data
    real_reference(root,4,'positive');
    direct_real_reference(root);
    folder=getenv('MHW_TASMAN_DATA_DIR');
    if isempty(folder), folder=fullfile(root,'data','tasman_sea'); end
    tasman_reference(root,folder,'none');
    tasman_reference(root,folder,'linear');
end
end
