% Test: interfaces/gslice_atoms | Gaussian scan atomic numbers
% Checks that an unsupported atom in a later orientation cannot
% overwrite any Gaussian input or batch file. Syntax:
%
%                     result=test_gslice_atoms()
%
% Outputs:
%
%    result - file preservation and element symbol checks
%
% talos@spindynamics.org

function result=test_gslice_atoms()

% Check consistency
grumble();

% Isolate the interactive exporter and supply its file selections
result=new_test_result('interfaces/gslice_atoms','Gaussian scan atomic numbers',...
                       'all selected atomic numbers must be valid before export.');
folder=tempname(); mkdir(folder);
home_dir=pwd();
cleanup=onCleanup(@()restore_folder(home_dir,folder));
writelines(["function [file,folder]=uigetfile(~,file)";"folder=[pwd filesep];";"end"],...
           fullfile(folder,'uigetfile.m'));
cd(folder);
writelines("#p HF/STO-3G","Gaussian header");

% Seed all three outputs before presenting a bad second geometry
files={'compute.bat','g16_input_1.gjf','g16_input_2.gjf'};
for n=1:numel(files)
    writelines("original",files{n});
end
rule=string(repmat('-',1,69));
header=["Standard orientation:";rule;"Center Atomic Atomic Coordinates";...
        "Number Number Type X Y Z";rule];
marker="-- Stationary point found.";
scan=[header;"112 6 0 0 0 0";rule;marker;header;"1 112 0 1 0 0";rule;marker];
writelines(scan,'Relaxed geometry scan log');

% Check the reported position and the original contents
diagnostic='';
try
    gslice();
catch err
    diagnostic=err.message;
end
result=test_true(result,'bad atom',contains(diagnostic,'geometry 2, row 1: unsupported atomic number 112'),...
                 'the diagnostic locates the unsupported element in the second geometry');
for n=1:numel(files)
    result=test_true(result,files{n},strcmp(strtrim(fileread(files{n})),'original'),...
                     'invalid atomic numbers leave existing output files intact');
end

% Distinguish centre numbers from atomic numbers at the upper boundary
writelines(replace(scan,"1 112 ","1 111 "),'Relaxed geometry scan log');
gslice();
result=test_true(result,'element symbols',contains(fileread(files{2}),'C       ')&&...
                 contains(fileread(files{3}),'Rg       '),...
                 'centre 112 is carbon and atomic number 111 is roentgenium');

end

% Restore the working directory before removing the fixtures
function restore_folder(home_dir,folder)
cd(home_dir);
rmdir(folder,'s');
end

% Input validation
function grumble()
end

