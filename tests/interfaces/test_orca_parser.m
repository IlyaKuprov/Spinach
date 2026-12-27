% Test: interfaces/orca_parser | ORCA log parser
% Tests the ORCA log parser on the logs bundled with the examples. Syntax:
%
%                    result=test_orca_parser()
%
% Outputs:
%
%     result  - regression test result with explanatory messages
%
% The test checks version detection, the mapping of ORCA's zero-based
% and incompletely printed nucleus numbering onto the atoms of the
% coordinate table, and the numerical values of the g-tensor and of
% the hyperfine tensors against the quantities that ORCA itself
% prints separately in the same logs, including the signed xy entries.
%
% ilya.kuprov@weizmann.ac.il

function result=test_orca_parser()

% Announce the test target
fprintf('TESTING: ORCA log parser\n');

% State the physical target of the test
result=new_test_result('interfaces/orca_parser',...
                       'ORCA log parser',...
                       'magnetic parameters are read from ORCA logs and attached to the correct atoms.');

% Locate the example logs bundled with Spinach
root_dir=fileparts(fileparts(fileparts(mfilename('fullpath'))));

% Methyl radical, a vacuum DFT calculation with a g-tensor and hyperfines
props=oparse(fullfile(root_dir,'examples','esr_liq_pulsed',...
                      'data_import','orca_methyl_radical.out'));
result=test_true(result,'version detection',strcmp(props.orca_version,'4.1.1'),...
                 'the parser branch is chosen from the ORCA version banner');
result=test_close(result,'methyl radical g-tensor',props.g_tensor.matrix(1,1),...
                  2.0022269,1e-7,1e-7,...
                  'the g-matrix is read from the electronic g-matrix section');
proton_hfc=gauss2mhz(props.hfc.full.matrix{2});
result=test_close(result,'methyl radical hyperfine',trace(proton_hfc)/3,...
                  -65.1341,1e-4,1e-4,...
                  'the isotropic hyperfine coupling matches the A(iso) printed by ORCA');

% Check the signed xy components at the precision of the printed tensors
result=test_close(result,'g-tensor xy',props.g_tensor.matrix(1,2),-0.0000004,5e-8,0,...
                  'the electronic g-matrix retains its printed xy component');
result=test_close(result,'hyperfine xy',proton_hfc(1,2),-0.0245,5e-5,0,...
                  'the proton hyperfine tensor retains its printed xy component in MHz');

% Replace the methyl g block with the same asymmetric tensor in both conventions
lines=readlines(props.filename);
row=find(strip(lines)=="The g-matrix:")+(1:3);
file_name=[tempname '.out'];
cleanup=onCleanup(@()delete(file_name));
lines(row)=["0 -2 0";"3 0 0";"0 0 4"];
writelines(lines,file_name);
[~,inter]=g2spinach(oparse(file_name),{'E'},0);
result=test_true(result,'field first',isequal(inter.zeeman.matrix{1},[0 -2 0; 3 0 0; 0 0 4]),...
                 'the full BgS matrix fixes both splittings and the electron spin frame');

% Older logs specify the field axes through the eigensystem of gT*g
lines(row)=["0 3 0";"-2 0 0";"0 0 4"];
lines(contains(lines,'BgS'))=[];
writelines(replace(lines,'g*gT','gT*g'),file_name);
[~,other]=g2spinach(oparse(file_name),{'E'},0);
result=test_true(result,'spin first',isequal(other.zeeman.matrix,inter.zeeman.matrix),...
                 'transposing the printed SgB matrix restores the same field and spin indices');

% Copper porphyrin, hyperfine tensors printed for the protons only
props=oparse(fullfile(root_dir,'examples','visualisation','porphyrine.out'));
tensor_atoms=find(~cellfun(@isempty,props.hfc.full.matrix));
proton_atoms=find(strcmp(props.symbols,'H'));
result=test_true(result,'skipped nucleus numbering',isequal(tensor_atoms,proton_atoms),...
                 'ORCA numbers printed nuclei from zero and skips the ones it was not asked about');
result=test_true(result,'unlisted copper isotope',strcmp(props.isotopes{1},'63Cu'),...
                 'an unlisted copper nucleus uses the ORCA magnetic isotope default');
result=test_true(result,'magnetic proton isotopes',isequal(size(props.isotopes),[props.natoms 1])&&...
                 all(strcmp(props.isotopes(proton_atoms),'1H')),...
                 'the column uses magnetic proton labels rather than quadrupolar deuterium labels');
result=test_true(result,'atom count',props.natoms==37,...
                 'the coordinate table sets the length of every per-atom output');

end

