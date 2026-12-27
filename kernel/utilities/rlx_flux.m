% Point-to-point magnetisation transfer in compiled local bases. Syntax:
%
%                       F=rlx_flux(spin_system)
%
% Parameters:
%
%    spin_system - Spinach data structure with a compiled basis and
%                  compiled rlx.flux_rate records and rlx.flux_type selector
%
% Outputs:
%
%    F           - sparse magnetisation flux relaxation superoperator
%
% i.kuprov@soton.ac.uk
%
% <https://spindynamics.org/wiki/index.php?title=rlx_flux.m>

function F=rlx_flux(spin_system)

% Check consistency
grumble(spin_system);

% Allocate the generator and retain the no-flux default
F=mprealloc(spin_system,0);
if ~ismember('flux',spin_system.rlx.theories)||...
   isempty(spin_system.rlx.flux_rate), return; end

% The original flux model uses spherical tensor basis labels
if ~strcmp(spin_system.bas.formalism,'sphten-liouv')
    error('magnetisation flux treatment is only available for sphten-liouv formalism.');
end

% Select the physical fate of correlations, as in the original flux model
switch spin_system.rlx.flux_type
    case 'intramolecular'
        transfer_corr=true;
    case 'intermolecular'
        transfer_corr=false;
    otherwise
        error('unrecognized type of magnetisation flux.');
end

% Process every rate record, including diagonal bath rates
flux=spin_system.rlx.flux_rate;
orders=cellfun(@(b)sum(logical(b),2),spin_system.bas.basis,'UniformOutput',false);
for n=1:size(flux,1)

    % Locate single- and multi-spin orders on either side
    spins=[flux{n,1:2}];
    rows=cell(2,2); labels=cell(2,2);
    parts=zeros(1,2); sites=zeros(1,2);
    for side=1:2

        % Locate the local spin and classify its tensor labels by order
        subst=which_subst(spin_system,spins(side));
        local=find(spin_system.chem.parts{subst}==spins(side));
        parts(side)=subst; sites(side)=local;
        descriptor=spin_system.bas.basis{subst};
        counts=orders{subst};
        for order=1:2
            if order==1
                mask=(counts==1)&(descriptor(:,local)~=0);
            else
                mask=(counts>1)&(descriptor(:,local)~=0);
            end
            rows{side,order}=spin_system.bas.offsets(subst)+find(mask);
            labels{side,order}=descriptor(mask,local);
        end

    end

    % Single-spin orders transfer in both models; correlations only within molecules
    for order=1:2

        % Transfer eligible orders between matching basis states
        if (order==1)||transfer_corr

            % Orders containing both spins were stationary in the original model
            [~,from_static,to_static]=intersect(rows{1,order},rows{2,order});
            rows{1,order}(from_static)=[]; labels{1,order}(from_static)=[];
            rows{2,order}(to_static)=[]; labels{2,order}(to_static)=[];

            % Within one substance only the moving tensor may change site
            if (order==2)&&(parts(1)==parts(2))

                % Swap endpoint columns without disturbing spectator labels
                offset=spin_system.bas.offsets(subst);
                source=descriptor(rows{1,order}-offset,:);
                target=descriptor(rows{2,order}-offset,:);
                source(:,sites)=source(:,fliplr(sites));

                % Match the unique basis rows in source order
                [found,index]=ismember(source,target,'rows');
                if (numel(index)~=size(target,1))||~all(found)
                    error('spin systems on either side of the reaction arrow have different topology or basis sets.');
                end
                rows{2,order}=rows{2,order}(index);

            elseif ~isequal(labels{1,order},labels{2,order})

                % Other transfers require matching endpoint labels
                error('spin systems on either side of the reaction arrow have different topology or basis sets.');

            end

            % Add the matched destination gains
            F=F+flux{n,3}*sparse(rows{2,order},rows{1,order},...
                               ones(size(rows{1,order})),size(F,1),size(F,2));

        end

        % Intermolecular flux destroys every source correlation, even on the diagonal
        F=F-flux{n,3}*sparse(rows{1,order},rows{1,order},...
                           ones(size(rows{1,order})),size(F,1),size(F,2));

    end

end

end

% Consistency enforcement
function grumble(spin_system)
if ~isstruct(spin_system)
    error('spin_system must be a structure.');
end
end

