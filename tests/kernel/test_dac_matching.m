% Test: kernel/dac_matching | Diels-Alder proton matching
% Checks proton transfer through both cycloaddition channels. Syntax:
%
%                    result=test_dac_matching()
%
% Outputs:
%
%    result - checks of the product sites in reactant spin order
%
% talos@spindynamics.org

function result=test_dac_matching()

% Load the molecular spin labels and reaction records
fprintf('TESTING: Diels-Alder proton matching\n');
result=new_test_result('kernel/dac_matching','Diels-Alder proton matching',...
                       'Both channels preserve C-H bonds and relative stereochemistry.');
[sys,inter]=dac_reaction();

% Follow the diene chain, bridge pair, then acrylonitrile H7-H9
endo={'H16','H10','H11','H12','H17','H18','H15','H14','H13'};
exo={'H25','H19','H20','H21','H26','H27','H23','H24','H22'};
expected={endo,exo};
for reaction=inter.chem.reactions

    % Sort by source spin and check complete coverage of the product
    pairs=sortrows(reaction{1}.matching);
    product=reaction{1}.products;
    result=test_true(result,'proton bijection',...
                     isequal(pairs(:,1)',1:9)&&...
                     isequal(sort(pairs(:,2))',inter.chem.parts{product}),...
                     'each reactant and product proton occurs exactly once');
    result=test_true(result,'product sites',...
                     isequal(sys.labels(pairs(:,2)),expected{product-2}),...
                     'the diene skeleton and cis and trans relationships survive');

end

end

