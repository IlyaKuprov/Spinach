% Test: kernel/cce_ccex_fixtures | CCEX fixture parity
% Pinned CCEX analytic and reduced-basic01 reference comparisons. Syntax:
%
%                    result=test_cce_ccex_fixtures()
%
% Outputs:
%
%     result - scalar Spinach regression-test result structure
%
% CCEX cbcde24292e0e99755967267fe7c477fc029cb4d, CPU executable.
% Saved decimal traces print ten digits after the point. The basic01
% reduction uses the nearest six sites from its 978-spin selected bath.
% Input units are Angstrom, Gauss, ms, and rad/(ms Gauss); no isotope
% constants are silently substituted for the reference's declared values.
% Hahn manifold-overlap traces are conjugated for the fixed physical receiver;
% FID traces and the pinned external data are unchanged.
%
% ilya.kuprov@weizmann.ac.il

function result=test_cce_ccex_fixtures()

% Load externally executed complex reference trajectories
result=new_test_result('kernel/cce_ccex_fixtures','CCEX fixture parity',...
                       'Analytic FID/Hahn and basic01 nearest-six CCE2.');
data=jsondecode(fileread(fullfile(fileparts(mfilename('fullpath')),...
                                  'test_cce_ccex_data.json')));
errors=zeros(1,numel(data));
for f=1:numel(data)

    % Read the fixture from a cell or structure array
    if iscell(data)
        fixture=data{f};
    else
        fixture=data(f);
    end
    xyz=fixture.xyz;
    if isvector(xyz)
        xyz=reshape(xyz,1,3);
    end
    nb=size(xyz,1);
    centre=fixture.center(:).';

    % Construct the source's full Cartesian point-dipole tensors
    sys.isotopes=[{'14N'} repmat({'13C'},1,nb)];
    sys.magnet=0;
    sys.output='hush';
    sys.disable={'hygiene'};
    sys.parallel={'local',1};
    sys.tols.cce_atol=1e-7;
    sys.tols.cce_rtol=1e-7;
    sys.tols.cce_mem=2^29;
    inter.zeeman.matrix=repmat({zeros(3)},1,nb+1);
    inter.coupling.matrix=cell(nb+1);
    inter.coordinates=mat2cell([centre;xyz],ones(1,nb+1),3).';
    spin_system=create(sys,inter);
    spin_system.inter.coupling.matrix=cell(0,3);
    gamma_n=6.728284;
    gamma_e=-17608.597050;
    for j=1:nb

        % Set the nuclear Zeeman term and electron coupling
        spin_system.inter.zeeman.matrix{j+1}(3,3)=-gamma_n*500*1000;
        r=xyz(j,:)-centre;
        spin_system=cce_test_write(spin_system,[1 j+1],dipolar(r,gamma_e,gamma_n));

        % Match the external reference's explicit projected observed Sz model
        tensor_value=cce_test_read(spin_system,[1 j+1]);
        tensor_value(:,1:2)=0;
        spin_system=cce_test_write(spin_system,[1 j+1],tensor_value);
        for k=j+1:nb
            r=xyz(j,:)-xyz(k,:);
            if norm(r,2)<=fixture.rdip
                spin_system=cce_test_write(spin_system,[j+1 k+1],dipolar(r,gamma_n,gamma_n));
            end
        end

    end

    % Use ms=+1 and ms=0 manifolds and a selective logical pi pulse
    p.observed=1;
    p.cce.bath_spins=2:nb+1;
    p.cce.approximation='projected';
    p.cce.order=fixture.order;
    p.transition.alpha=[1;0;0];
    p.transition.beta=[0;1;0];
    p.orientation=[0 0 0];
    p.cce.interaction_cutoff=Inf;
    p.cce.meanfield='none';
    p.times=fixture.times_ms(:).'/1000;
    pulse_sequence=@free_evolution;
    if fixture.pulses==1
        pulse_sequence=@hahn_echo;
    end
    p.transition.spins=p.observed;
    [value,actual]=clexpn(spin_system,pulse_sequence,p,'labframe');
    reference=fixture.real+1i*fixture.imag;
    if fixture.pulses==1
        reference=conj(reference);
    end

    % Check the available cluster traces
    if isfield(fixture,'raw')

        % Compare individual cluster records when supplied
        for j=1:numel(fixture.raw)

            % Match each raw reference to its cluster sites
            expected=fixture.raw(j);
            sites=sort(expected.sites(:).');
            index=find(arrayfun(@(r)isequal(r.sites,sites),actual.clusters),1)+1;
            if isempty(sites)
                index=1;
            end
            record=actual.raw{1}(index);
            ref=expected.real+1i*expected.imag;
            if fixture.pulses==1
                ref=conj(ref);
            end

            % Allow half a printed unit in each Cartesian component
            passed=printed_trace(record.value,ref,record);
            result=test_true(result,'CCEX raw subset',passed,...
                             'Raw singleton and pair traces agree before expansion.');

        end

    end

    % Check the complete curve against its pointwise bounds
    [passed,errors(f)]=printed_trace(value,reference,actual.reduction);
    result=test_true(result,'CCEX printed curve',passed,...
                     'Half the last printed unit plus measured propagation/reduction bound.');

end
metrics.maximum_errors=errors;

% Report the measured metrics
disp(metrics);

end

% Reproduce the reference's published point-dipole coefficient in rad/s
function tensor=dipolar(r,g1,g2)

% Convert the source point-dipole tensor into angular frequency
distance=norm(r,2);
tensor=1000*1.054571729*g1*g2*(eye(3)-3*(r.'*r)/distance^2)/distance^3;

end

% Compare complete traces without sharing error allowances between times
function [passed,peak]=printed_trace(value,reference,record)

% Reject missing samples before computing differences or maxima
bound=record.abs_error_bound;
passed=isequal(size(value),size(reference),size(record.valid),size(bound))&&...
       islogical(record.valid)&&all(record.valid,'all')&&isreal(bound)&&...
       all(isfinite(value),'all')&&all(isfinite(reference),'all')&&...
       all(isfinite(bound)&(bound>=0),'all');
if ~passed
    peak=Inf;
    return
end

% Use the maximum error for reporting only
deviation=abs(value-reference);
passed=all(deviation<=bound+sqrt(2)*0.5e-10,'all');
peak=max(deviation,[],'all');

end

