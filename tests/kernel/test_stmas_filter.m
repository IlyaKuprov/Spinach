% Test: kernel/transition_filter | STMAS transition support projector
% Checks the STMAS transition support projector for spin 3/2 and spin 5/2,
% including spectators on both sides of the selected spin. Syntax:
%
%                     result=test_stmas_filter()
%
% Outputs:
%
%     result - scalar regression test result structure with explanatory messages
%
% talos@spindynamics.org

function result=test_stmas_filter()

% State the target of the test
result=new_test_result('kernel/transition_filter',...
                       'STMAS transition support projector',...
                       'selected Zeeman coherences retain their amplitudes and spectator states.');

% Configure the three-spin test system at zero field
sys.magnet=0;
inter.zeeman.scalar={0,0,0};

% Complete Zeeman Liouville basis
bas.formalism='zeeman-liouv';
bas.approximation={'none'};

% Select the spin-3/2 and spin-5/2 nuclei
isotopes={'87Rb','27Al'};

% Test each quadrupolar spin between unlike spectators in product order
for n=1:numel(isotopes)

    % Build the three-spin system
    sys.isotopes={'1H',isotopes{n},'2H'};
    spin_system=test_spin_system(sys,inter,bas);

    % Identify the central transition (CT) level pair
    mult=spin_system.comp.mults(2);
    ct_pair=[mult/2 mult/2+1];

    % Enumerate satellite level pairs by excluding the CT
    rows=(1:mult-1)';
    sat_pairs=[rows rows+1];
    sat_pairs(ct_pair(1),:)=[];

    % Label the checks with the selected isotope
    label=[isotopes{n} ' '];

    % Reconstruct satellite support after subtracting the central ladder element
    ladder=diag(sqrt(rows.*(mult-rows)),1);
    ct=centrans(mult,'+');
    [sat_rows,sat_cols]=find(ladder-(mult/2)*ct);

    % Check both satellite branches against the ladder support
    result=test_close(result,[label 'satellite branches'],...
                      [sat_rows sat_cols],sat_pairs,0,0,...
                      'both satellite branches are in the positive coherence order and exclude the CT');

    % Build a complex test matrix with two proton and three deuteron levels
    dim=6*mult;
    rho=reshape((1:dim^2).'+1i*(dim^2:-1:1).',dim,dim);

    % Initialise the reference for positive satellite selection
    retained=zeros(dim);

    % Sum the satellite contributions using explicit Hilbert-space projectors
    for k=1:size(sat_pairs,1)

        % Construct the single-spin row and column projectors
        row_proj=sparse(sat_pairs(k,1),sat_pairs(k,1),1,mult,mult);
        col_proj=sparse(sat_pairs(k,2),sat_pairs(k,2),1,mult,mult);

        % Extend the projectors with spectator identities
        row_proj=kron(speye(2),kron(row_proj,speye(3)));
        col_proj=kron(speye(2),kron(col_proj,speye(3)));

        % Add the term P_a rho P_b to the satellite reference
        retained=retained+row_proj*rho*col_proj;

    end

    % Compare the filtered state with the Hilbert-space reference
    P=stmas_filter(spin_system,2,sat_pairs);
    result=test_close(result,[label 'selected entries'],...
                      P*rho(:),retained(:),0,0,...
                      'complex amplitudes are unchanged, including off-diagonal spectator entries');

    % Check sparse storage and idempotence
    result=test_true(result,[label 'sparse idempotence'],...
                     issparse(P)&&isequal(P*P,P),...
                     'a second application neither scales nor removes retained entries');

    % Check the union of duplicate integer pairs
    result=test_true(result,[label 'duplicate integer pairs'],...
                     isequal(P,stmas_filter(spin_system,uint8(2),...
                                            uint8([sat_pairs; sat_pairs]))),...
                     'integer level indices are accepted and duplicate pairs form a union');

    % Construct the central transition in both representations
    ct_full=kron(speye(2),kron(ct,speye(3)));
    ct_state=coil_state(spin_system,'CT+',2);

    % Allow roundoff for tensor analysis and synthesis in mult^2 coordinates
    ct_rel_tol=2*numel(ct)*eps;

    % Check the CT normalisation in the native representation
    result=test_close(result,[label 'unit CT amplitude'],...
                      ct_state,ct_full(:),0,ct_rel_tol,...
                      'Spinach CT+ is a unit matrix element, not the central ladder coefficient');

    % Check that the CT projector preserves the positive central coherence
    P_ct=stmas_filter(spin_system,2,ct_pair);
    result=test_close(result,[label 'CT isolation'],...
                      P_ct*ct_state,ct_full(:),0,ct_rel_tol,...
                      'the CT projector preserves the central coherence');

    % Check satellite rejection and directional isolation of the CT
    result=test_true(result,[label 'rejected coherences'],...
                     nnz(P_ct*P)==0&&...
                     nnz(P_ct*coil_state(spin_system,'CT-',2))==0,...
                     'central and satellite coherences are disjoint, and reverse CT is rejected');

end

% Refuse level indices outside the selected spin
try
    stmas_filter(spin_system,2,[1 mult+1]);
    refused=false;
catch err
    refused=strcmp(err.identifier,'Spinach:stmas_filter:levels');
end

% Check the out-of-range level diagnostic
result=test_true(result,'invalid level index',refused,...
                 'a level outside the selected spin is reported rather than indexed');

% Build a separate system in Zeeman Hilbert coordinates
bas.formalism='zeeman-hilb';
hilb_system=basis(spin_system,bas);

% Refuse a different coordinate representation
try
    stmas_filter(hilb_system,2,ct_pair);
    refused=false;
catch err
    refused=strcmp(err.identifier,'Spinach:stmas_filter:basis');
end

% Check the unsupported-basis diagnostic
result=test_true(result,'invalid formalism',refused,...
                 'column-stretched masks do not act directly on Hilbert matrices');

% An empty selection is the zero projector
P=stmas_filter(spin_system,2,zeros(0,2));
result=test_true(result,'empty selection',...
                 nnz(P)==0&&isequal(size(P),[dim^2 dim^2]),...
                 'an empty union keeps no elements but preserves the Liouville dimension');

end


