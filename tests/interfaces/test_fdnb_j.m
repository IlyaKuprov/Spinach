% Test: interfaces/fdnb_j | FDNB fluorine-proton scalar couplings
% Checks the FDNB total J erratum and reconstruction from K. Syntax:
%
%                       result=test_fdnb_j()
%
% Outputs:
%
%     result - checks of the printed couplings and the imported
%              fluorine-proton couplings in Hz
%
% Gaussian prints K to within 0.5e-6 Hz here. The largest rounding
% bound on the four-term sum is 0.5*(1e-4+1e-6+1e-5+1e-6) Hz.
% The two spin-half g-factors are twice the printed magnetic moments.

function result=test_fdnb_j()

% Read the archived calculation
result=new_test_result('interfaces/fdnb_j','FDNB fluorine-proton scalar couplings',...
                       'the F10-H8 total disagrees with both K and the four contributions');
root_dir=fileparts(fileparts(fileparts(mfilename('fullpath'))));
props=gparse(fullfile(root_dir,'examples','standard_systems','fdnb.log'));

% Compare the three reduced couplings with the sums of FC, SD, PSO, and DSO
g_prod=4*2.628867*2.792846;
from_k=g_prod*props.k_couplings(10,7:9);
totals=[6.420922 9.839545 3.204160];
result=test_true(result,'component sums',all(abs(from_k-totals)<=g_prod*0.5e-6+5.6e-5),...
                 'the K table and the four contributions agree within printed precision');

% Locate the sole inconsistent fluorine-proton entry
printed=props.j_couplings(10,7:9);
result=test_true(result,'printed totals',isequal(printed,[6.42092 9.30000 3.20416]),...
                 'the parser preserves the archived F10-H8 value of 9.3 Hz');

% Check that inconsistent input is refused
refused=false;
try
    g2spinach(props,{'H','F'},[32.0 270.0],[]);
catch exception
    refused=contains(exception.message,'J-couplings printed in the log');
end
result=test_true(result,'inconsistent J table',refused,...
                 'the printed J table must not override the K table');

% Recover the full pair couplings from the two halves used by Spinach
[~,inter]=g2spinach(rmfield(props,'j_couplings'),{'H','F'},[32.0 270.0],[]);
J=cell2mat(inter.coupling.scalar);
result=test_close(result,'rebuilt couplings',J(4,1:3)+J(1:3,4)',from_k,0,3e-3,...
                  'the importer allows 0.3 percent scatter between isotope tables');

% Keep the weakest fluorine-proton pair above a 3 Hz cutoff
options.min_j=3;
[~,inter]=g2spinach(rmfield(props,'j_couplings'),{'H','F'},[32.0 270.0],options);
result=test_true(result,'K-derived cutoff',isequal(cell2mat(inter.coupling.scalar(4,1:3)),J(4,1:3)),...
                 'the threshold applies to the full pair coupling');

% Check both directions at and below the printed J cutoff
props=rmfield(props,'k_couplings');
props.j_couplings(10,7:8)=[-3 2.99];
props.j_couplings(7:8,10)=[-3; 2.99];
[~,inter]=g2spinach(props,{'H','F'},[32.0 270.0],options);
J=cell2mat(inter.coupling.scalar);
result=test_true(result,'printed J cutoff',isequal(J(4,1:2),[-1.5 0],J(1:2,4)'),...
                 'retain equality with its sign and reject smaller magnitudes');

% Test unequal contributions at, below, and above the pair threshold
props.j_couplings(10,7:9)=[-5 8 1];
props.j_couplings(7:9,10)=[-1; -4; 7];
[~,inter]=g2spinach(props,{'H','F'},[32.0 270.0],options);
J=cell2mat(inter.coupling.scalar);
result=test_true(result,'asymmetric pair cutoff',...
                 isequal(J(4,1:3),[-2.5 0 0.5])&&isequal(J(1:3,4),[-0.5; 0; 3.5]),...
                 'keep or erase both entries according to the magnitude of their sum');

end

