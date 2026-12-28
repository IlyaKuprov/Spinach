% Test: interfaces/fid2pipe_text | NMRPipe temporary file ownership
% Checks that a converter failure preserves unrelated files. Syntax:
%
%                      result=test_fid2pipe_text()
%
% Outputs:
%
%    result - converter error and temporary file checks
%
% talos@spindynamics.org

function result=test_fid2pipe_text()

% Describe the export contract
result=new_test_result('interfaces/fid2pipe_text','NMRPipe temporary file ownership',...
                       'a failed conversion removes only its own text input.');

% Use a non-executable converter in a disposable working directory
folder=tempname;
mkdir(folder);
old_dir=cd(folder);
restore_dir=onCleanup(@()cd(old_dir));
mkdir('com');
mkdir('nmrbin.linux212_64');
writelines("exit 1",'com/txt2pipe.tcl');
writelines("",'nmrbin.linux212_64/nmrPipe');
writelines("echo",'sample_pos.txt');
writelines("anti-echo",'sample_neg.txt');

% Restore the NMRPipe environment after the call
names={'PATH','LD_LIBRARY_PATH','TCLPATH','TCL_LIBRARY','TK_LIBRARY',...
       'BLT_LIBRARY','NMRBASE','NMRBIN','NMRTXT'};
values=cellfun(@getenv,names,'UniformOutput',false);
restore_env=onCleanup(@()cellfun(@setenv,names,values));

% Supply paired complex records
spin_system.inter.magnet=14.1;
spin_system.comp.isotopes={'15N','1H'};
parameters.spins=spin_system.comp.isotopes;
parameters.npoints=[2 2];
parameters.offset=[-7200 2800];
parameters.sweep=[2000 10000];
fid.pos=[1 1i; 1i -1];
fid.neg=conj(fid.pos);

% Require a failure after the text input has been written
failed=false;
try
    fid2pipe(spin_system,'sample',fid,parameters,'.');
catch err
    failed=startsWith(err.message,'NMRPipe conversion failed:');
end
result=test_true(result,'converter',failed,'conversion must fail');

% Check both original files and reject leftover converter inputs
intact=isfile('sample_pos.txt')&&isfile('sample_neg.txt')&&...
       isequal(readlines('sample_pos.txt','EmptyLineRule','skip'),"echo")&&...
       isequal(readlines('sample_neg.txt','EmptyLineRule','skip'),"anti-echo");
result=test_true(result,'ownership',intact,'original text files must survive');
result=test_true(result,'cleanup',numel(dir(fullfile('**','*.txt')))==2,'no temporary input may remain');

% Leave the working directory before removing it
clear restore_dir
rmdir(folder,'s');

end

