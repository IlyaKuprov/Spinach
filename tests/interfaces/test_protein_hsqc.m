% Test: interfaces/protein_hsqc | Backbone HSQC amide selection
% Checks the side-chain additions against model 1 of ubiquitin. Syntax:
%
%                    result=test_protein_hsqc()
%
% Outputs:
%
%     result - exact comparison of residue numbers and atom names
%
% talos@spindynamics.org

function result=test_protein_hsqc()

% Describe the expected selection
result=new_test_result('interfaces/protein_hsqc','Backbone HSQC amide selection',...
                       'Only ASN and GLN amide groups extend the backbone.');

% Keep unassigned atoms so that each amide contributes four spins
protein_dir=fullfile(fileparts(mfilename('fullpath')),'..','..',...
                     'examples','standard_systems','proteins');
pdb_file=fullfile(protein_dir,'1d3z.pdb');
bmrb_file=fullfile(protein_dir,'1d3z.bmrb');
options.pdb_mol=1;
options.noshift='keep';
options.select='backbone-hsqc';
[sys,~,aux]=protein(pdb_file,bmrb_file,options);

% Identify all atoms beyond the backbone and its beta sites
side=~ismember(sys.labels,{'H','N','C','CA','HA','HA2','HA3',...
                           'CB','HB','HB1','HB2','HB3'});
actual=string(aux.pdb_aa_num(side))+":"+string(sys.labels(side));

% Enumerate the two asparagines and six glutamines in the PDB model
asn=string([25;60])+":"+["CG","ND2","HD21","HD22"];
gln=string([2;31;40;41;49;62])+":"+["CD","NE2","HE21","HE22"];
result=test_true(result,'side-chain atoms',isequal(sort(actual(:)),sort([asn(:);gln(:)])),...
                 'HSQC must add exactly the eight side-chain amide groups.');

end

