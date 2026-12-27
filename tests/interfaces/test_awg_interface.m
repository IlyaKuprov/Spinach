% Test: interfaces/awg_interface | SpinJet acquisition file isolation
% Checks SpinJet transfers with a substitute Python script instead
% of a spectrometer. Requires the python command used by py_run.
% Syntax:
%
%                   result=test_awg_interface()
%
% Outputs:
%
%    result - checks on transferred values and existing files
%
% talos@spindynamics.org

function result=test_awg_interface()

% Check consistency
grumble();

% Define the acquisition contract
result=new_test_result('interfaces/awg_interface','SpinJet acquisition file isolation',...
                       'acquisition returns both quadratures without disturbing existing data.');

% Substitute a file producer for the Bruker experiment
root=tempname;
folder=fullfile(root,'interfaces','spinjet','Xepr_python');
mkdir(folder);
cleanup=onCleanup(@()rmdir(root,'s'));
spin_system.sys.root_dir=root;
writelines(["import sys";...
            "for suffix, value in zip(('_X', '_rY', '_iY'), ('0', '2', '-3')):";...
            "    with open(sys.argv[3]+suffix+'.txt', 'w') as f:";...
            "        f.write(value)"],fullfile(folder,'Xepr_getdata.py'));

% Protect a previous measurement with the same prefix
prefix=fullfile(root,'scan');
file_name=[prefix '_rY.txt'];
writelines("previous measurement",file_name);
previous=fileread(file_name);

% Acquire both quadratures without touching the previous measurement
data=awg_interface(spin_system,'acquire_data',{'Signal','AWGTransient',prefix});
result=test_true(result,'signal',isequal([data.X data.rY data.iY],[0 2 -3]),...
                 'the abscissa and both signed amplitudes must survive transfer');
result=test_true(result,'existing data',isfile(file_name)&&strcmp(fileread(file_name),previous),...
                 'the previous measurement must remain intact');

end

% Consistency enforcement
function grumble()
end

