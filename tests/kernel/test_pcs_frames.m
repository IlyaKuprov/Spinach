% Test: kernel/pcs_frames | PCS coordinate dimensions
% Checks that sites occupy rows and frames cannot be silently
% discarded. Syntax:
%
%                 result=test_pcs_frames()
%
% Outputs:
%
%    result - regression result with explanatory messages

function result=test_pcs_frames()

% Identify the test
result=new_test_result('kernel/pcs_frames','PCS coordinate dimensions',...
                       'Distinguish two sites from two coordinate frames.');

% Place two axial sites at twice the separation from the centre
sites=[0 0 4; 0 0 8];
centre=[0 0 0];
chi=diag([-1 -1 2]);
ranges=[-8 8 -8 8 -2 14];

% Check the inverse cube law for the point and monopole models
pcs=[ppcs(sites,centre,chi) lpcs(sites,centre,0,{1},chi)];
result=test_close(result,'axial shifts',pcs(1,:)./pcs(2,:),[8 8],0,sqrt(eps),...
                  'doubling the distance reduces each shift eightfold');

% Check that each site has its own interpolation stencil
P=interpmat([9 9 9],ranges,sites);
result=test_true(result,'site rows',(size(P,1)==2)&&~isequal(P(1,:),P(2,:)),...
                 'distinct grid nodes must have different weights');

% Present the same coordinates as separate frames
frames=cat(3,sites(1,:),sites(2,:));
parameters.equation='kuprov';
parameters.gpu=false;
parameters.xyz=frames;
parameters.xyz_all=sites;
parameters.expt_pcs=pcs(1,1);
all_sites=parameters;
all_sites.xyz=sites(1,:);
all_sites.xyz_all=frames;
calls={@()ppcs(frames,centre,chi),@()lpcs(frames,centre,0,{1},chi),...
       @()interpmat([9 9 9],ranges,frames),@()kpcs(ones(9,9,9),chi,ranges,frames,'fft'),...
       @()ilpcs(frames,pcs(:,1),0,centre),@()ipcs(parameters,9,1),...
       @()ipcs(all_sites,9,1)};
names={'ppcs','lpcs','interpmat','kpcs','ilpcs','ipcs','ipcs'};
fields={'nxyz','nxyz','xyz','nxyz','nxyz','parameters.xyz ','parameters.xyz_all '};

% Require the coordinate check rather than a downstream failure
for n=1:numel(calls)
    rejected=false;
    try
        calls{n}();
    catch err
        rejected=startsWith(err.message,fields{n})&&strcmp(err.stack(1).name,'grumble')&&...
                 strcmp(err.stack(1).file,which(names{n}));
    end
    result=test_true(result,names{n},rejected,'coordinate stacks must be rejected');
end

end

