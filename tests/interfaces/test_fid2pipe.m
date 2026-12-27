% Test: interfaces/fid2pipe | Paired NMRPipe export
% Checks that a failed echo or anti-echo conversion or installation
% never mixes acquisitions. A Linux converter stub emits the branch
% name, so file contents must match exactly. Syntax:
%
%                    result=test_fid2pipe()
%
% Outputs:
%
%     result  - regression test result with explanatory messages

function result=test_fid2pipe()

% State the physical target
result=new_test_result('interfaces/fid2pipe','Paired NMRPipe export',...
                       'echo and anti-echo files must belong to one acquisition.');

% The NMRPipe interface targets Linux
if ~isunix||ismac
    disp('SKIP: Linux NMRPipe converter required');
    return
end

% Restore the caller's converter environment on exit
names={'PATH','LD_LIBRARY_PATH','TCLPATH','TCL_LIBRARY','TK_LIBRARY',...
       'BLT_LIBRARY','NMRBASE','NMRBIN','NMRTXT'};
guards=cell(size(names));
for n=1:numel(names)
    key=names{n};
    value=getenv(key);
    guards{n}=onCleanup(@()setenv(key,value));
end

% Prepare a private converter that can fail on either component
folder=tempname();
mkdir(folder);
cleanup=onCleanup(@()rmdir(folder,'s'));
mkdir(folder,'com');
mkdir(folder,'nmrbin.linux212_64');
fclose(fopen(fullfile(folder,'nmrbin.linux212_64','nmrPipe'),'w'));
script=fullfile(folder,'com','txt2pipe.tcl');
writelines(["#!/bin/sh";"branch=$(basename ""$2"" .txt)";...
            "test ! -f ""$NMRBASE/$branch"" || exit 1";...
            "printf %s ""$branch"""],script);
java.io.File(script).setExecutable(true);

% Specify a two-dimensional acquisition
spin_system.inter.magnet=14.1;
spin_system.comp.isotopes={'13C','1H'};
parameters.spins=spin_system.comp.isotopes;
parameters.npoints=[2 3];
parameters.offset=[3000 500];
parameters.sweep=[12000 8000];
fid.pos=[1 2;3 4;5 6]+1i;
fid.neg=conj(fid.pos);

% Seed a previous acquisition
root=fullfile(folder,'pair');
pos=[root '_pos.fid'];
neg=[root '_neg.fid'];
writelines("old echo",pos);
writelines("old anti-echo",neg);
echo=fileread(pos);
anti=fileread(neg);

% Fail each conversion and compare both files byte for byte
for branch={'pos','neg'}

    % Select the failing component
    marker=fullfile(folder,branch{1});
    fclose(fopen(marker,'w'));
    try
        fid2pipe(spin_system,root,fid,parameters,folder);
        failed=false;
    catch err
        failed=contains(err.message,'NMRPipe conversion failed');
    end
    delete(marker);
    result=test_true(result,[branch{1} ' failure'],failed&&strcmp(fileread(pos),echo)&&...
                     strcmp(fileread(neg),anti),'conversion failure must leave the old pair intact');

end

% Check successful replacement of both originals
fid2pipe(spin_system,root,fid,parameters,folder);
result=test_true(result,'replacement',strcmp(fileread(pos),'pos')&&strcmp(fileread(neg),'neg'),...
                 'both files must contain the new acquisition');

% Block installation of the second component with and without an old echo
delete(neg);
mkdir(neg);
writelines("old echo",pos);
for n=1:2

    % Require the installation error and the original first-file state
    try
        fid2pipe(spin_system,root,fid,parameters,folder);
        failed=false;
    catch err
        failed=contains(err.message,'directory');
    end
    if n==1
        restored=strcmp(fileread(pos),echo);
        delete(pos);
    else
        restored=~isfile(pos);
    end
    result=test_true(result,['rollback ' num2str(n)],failed&&restored&&isfolder(neg),...
                     'a blocked anti-echo must not leave a new echo behind');

end

end

