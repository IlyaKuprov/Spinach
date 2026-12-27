% Test: interfaces/nuc_phosphate | RNA phosphate oxygen names
% Checks that renaming excluded phosphate oxygens leaves the imported
% spin system and interactions unchanged. Syntax:
%
%                      result=test_nuc_phosphate()
%
% Outputs:
%
%    result - exact comparisons for both missing shift policies
%
% talos@spindynamics.org

function result=test_nuc_phosphate()

% Describe the import contract
result=new_test_result('interfaces/nuc_phosphate','RNA phosphate oxygen names',...
                       'phosphate oxygen aliases must not affect the spin model.');

% Rename both non-bridging oxygens in the RNA structure
root=fileparts(fileparts(fileparts(mfilename('fullpath'))));
folder=fullfile(root,'examples','nmr_nucleic');
pdb_file=fullfile(folder,'example.pdb');
shift_file=fullfile(folder,'example.txt');
alt_file=[tempname '.pdb'];
cleanup=onCleanup(@()delete(alt_file));
lines=replace(readlines(pdb_file),[" O1P "," O2P "],[" OP1 "," OP2 "]);
writelines(lines,alt_file);

% Compare all spins and interactions with and without unassigned spins
options.deut_list={};
for mode={'delete','keep'}

    % Import the same molecule under both naming conventions
    options.noshift=mode{1};
    [sys,inter]=nuclacid(pdb_file,shift_file,options);
    [alt_sys,alt_inter]=nuclacid(alt_file,shift_file,options);
    result=test_true(result,mode{1},isequaln(sys,alt_sys)&&isequaln(inter,alt_inter),...
                     'the two names describe the same excluded oxygens');

end

end

