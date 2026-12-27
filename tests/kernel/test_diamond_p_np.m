% Test: kernel/diamond_p_np | Phosphorus hyperfine tensors in NP8 and NP9
% Check the phosphorus sites against Table 5 of https://doi.org/10.3390/cryst7080237.
% Syntax:
%
%                    result=test_diamond_p_np()
%
% Outputs:
%
%    result - isotope and principal value checks for each orientation

function result=test_diamond_p_np()

% Crystal rotations preserve the hyperfine principal values to roundoff
result=new_test_result('kernel/diamond_p_np','NP8 and NP9',...
                       'NP8 has one phosphorus site and NP9 has two inequivalent sites.');

% Sorted principal values in mT, one column per phosphorus site
centres={'np8','np9'};
sites={{'E','31P'},{'E','31P','31P'}};
values={[3.2; 3.2; 5.6],[8.8 1.4; 8.8 2.2; 13.6 2.2]};
hz_per_mt=abs(spin('E'))/(2*pi)*1e-3;

% Check both centres in all supported crystal orientations
for n=1:numel(centres)

    % Select the centre
    parameters.centre=centres{n};
    for plane={'111','110','100'}

        % Check the nuclear multiplicity before indexing the couplings
        parameters.orientation=plane{1};
        [sys,inter]=diamond_p(parameters);
        label=[parameters.centre ' ' parameters.orientation];
        [result,passed]=test_true(result,label,isequal(sys.isotopes,sites{n}),...
                                  'the isotope list must match the reported sites');
        if ~passed, continue; end

        % Compare each site after reversing the field-to-frequency conversion
        for k=1:size(values{n},2)

            % Allow for rounding in the rotations and eigensolver
            A=inter.coupling.matrix{1,k+1}/hz_per_mt;
            result=test_close(result,[label ' P' num2str(k)],sort(eig(A)),...
                              values{n}(:,k),0,100*eps,'principal values in mT');

        end

    end

end

end

