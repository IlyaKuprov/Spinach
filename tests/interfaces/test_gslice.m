% Test: interfaces/gslice | Gaussian scan point export
% Tests geometry selection and rejection before file creation. Syntax:
%
%                      result=test_gslice()
%
% Outputs:
%
%     result - checks of scan order and preservation of existing files
%
% talos@spindynamics.org

function result=test_gslice()

% Describe the scan contract
result=new_test_result('interfaces/gslice','Gaussian scan point export',...
                       'each stationary point supplies its own geometry.');

% Confine the file picker and generated files to a disposable directory
folder=tempname();
mkdir(folder);
pwd_before=pwd;
cleanup=onCleanup(@()restore_dir(pwd_before,folder));
cd(folder);
writelines(["function [file,folder]=uigetfile(~,title)";...
            "folder=[pwd filesep];";...
            "if strcmp(title,'Gaussian header')";...
            "    file='header.txt';";...
            "else";...
            "    file='scan.log';";...
            "end";...
            "end"],'uigetfile.m');
rehash;
writelines(["#p hf/sto-3g";"";"Hydrogen";"";"0 1"],'header.txt');

% Two hydrogen bond lengths in standard orientation
bar=string(repmat('-',1,69));
flag=" -- Stationary point found.";
first=[" Standard orientation:";bar;...
       " Center Atomic Atomic Coordinates (Angstroms)";...
       " Number Number Type X Y Z";bar;...
       " 1 1 0 0.000000 0.000000 -0.360000";...
       " 2 1 0 0.000000 0.000000  0.360000";bar];
second=replace(first,"360000","400000");
input_geom=replace(second,"Standard","Input");
restart=[first;flag;first;" Normal termination of Gaussian 16";" Entering Gaussian System"];

% Reject missing, empty, and unterminated tables before export
scans={first,[flag;second;flag],[restart;flag],...
       [first;flag;second(1:5);bar;flag],[first;flag;second(1:end-1);flag;bar]};
writelines("sentinel",'compute.bat');
sentinel=fileread('compute.bat');
for n=1:numel(scans)

    % Call the interactive entry point with local fixture selections
    writelines(scans{n},'scan.log');
    rejected=false;
    try
        gslice();
    catch err
        rejected=contains(err.message,{'stationary points','orientation'});
    end

    % Check the original script and absence of numbered inputs
    result=test_true(result,['invalid scan ' num2str(n)],...
                     rejected&&strcmp(fileread('compute.bat'),sentinel)&&isempty(dir('*.gjf')),...
                     'a bad scan must not export any point or replace the script');

end

% Export a scan without standard orientations
writelines([input_geom;flag],'scan.log');
gslice();
result=test_true(result,'input orientation',contains(fileread('g16_input_1.gjf'),'-0.40000000'),...
                 'an input-only scan must supply its own coordinates');

% Ignore a repeated standard orientation before a restart
writelines([second;restart;input_geom;flag],'scan.log');
gslice();
result=test_true(result,'geometry order',numel(dir('*.gjf'))==2&&...
                 contains(fileread('g16_input_1.gjf'),'-0.36000000')&&...
                 contains(fileread('g16_input_2.gjf'),'-0.40000000'),...
                 'the final geometry of each interval supplies its numbered input');

% Match the batch commands to the numbered files
commands=readlines('compute.bat','EmptyLineRule','skip');
result=test_true(result,'command order',isequal(commands(4:end),...
                 ["C:\G16W\g16.exe g16_input_1.gjf";"C:\G16W\g16.exe g16_input_2.gjf"]),...
                 'the script must run each input once in scan order');

end

% Leave the fixture directory before removing it
function restore_dir(original,folder)

% Restore the working directory and discard the fixture
cd(original);
rmdir(folder,'s');

end

