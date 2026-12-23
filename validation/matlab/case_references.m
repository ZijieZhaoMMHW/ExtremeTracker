function case_references()
% Run after setup_extremetracker. Fixtures contain example outputs only.
folder=fullfile(fileparts(fileparts(fileparts(mfilename('fullpath')))),'test','fixtures');
for name={'atlantic','pacific','dateline','llc','australia'}
    id=name{1};
    switch id
        case 'atlantic'
            out=example_atlantic(false);
        case 'pacific'
            out=example_pacific(false);
            out=rmfield(out,{'byDay','byPath'});
        case 'australia'
            out=example_australia(false);
        otherwise
            out=example_volume(id,false);
    end
    save(fullfile(folder,['case_' id '.mat']),'-struct','out','-v7');
end
end
