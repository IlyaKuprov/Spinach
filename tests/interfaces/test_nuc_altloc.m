% Test: interfaces/nuc_altloc | Nucleic acid alternate locations
% Checks atom labels and coordinate order for alternate PDB locations.
% Syntax:
%
%                     result=test_nuc_altloc()
%
% Outputs:
%
%     result - checks for atom names, residues, and coordinates
%
% talos@spindynamics.org

function result=test_nuc_altloc()

% Describe the import contract
result=new_test_result('interfaces/nuc_altloc','Nucleic acid alternate locations',...
                       'location codes are not part of atom names.');

% Supply two locations of the same sugar carbon
file_name=[tempname '.pdb'];
cleanup=onCleanup(@()delete(file_name));
lines=["ATOM      1  C1'A  G B   1       1.000   2.000   3.000  0.50 10.00           C";...
       "ATOM      2  C1'B  G B   1       4.000   5.000   6.000  0.50 10.00           C"];
writelines(lines,file_name);

% Check both locations in file order
[res,types,names,xyz]=read_pdb_nuc(file_name);
result=test_true(result,'identity',isequal(names,{'C1''';'C1'''})&&...
                 isequal(res,[1;1])&&isequal(types,{'G';'G'}),...
                 'retain both records with the same atom and residue names');
result=test_true(result,'coordinates',isequal(xyz,{[1 2 3];[4 5 6]}),...
                 'retain both sets of coordinates in file order');

% Check the same atom without a location code
writelines("ATOM      1  C1'   G B   1       1.000   2.000   3.000  1.00 10.00           C",file_name);
[~,~,names]=read_pdb_nuc(file_name);
result=test_true(result,'blank location',isequal(names,{'C1'''}),...
                 'preserve the atom name without a location code');

end

