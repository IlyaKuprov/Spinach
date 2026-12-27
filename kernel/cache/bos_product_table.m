% Structure coefficient tables for the associative envelopes of 
% truncated Weyl algebras spanned by orthogonalised bosonic mo-
% nomials. Syntax:
%
%       [product_table_left,...
%        product_table_right]=bos_product_table(nlevels)
% 
% Parameters:
%
%     nlevels - number of bosonic ladder population levels 
%
% Outputs:
%
%     product_table_left
%     product_table_right - structure coefficients in
%                           the following conventions:
%
%      B{n}*E{m}=...+product_table_left(n,m,k)*E{k}+...
%
%      E{m}*B{n}=...+product_table_right(n,m,k)*E{k}+...
%
% Here E{j}=B{j}/norm(B{j},'fro'). Only the acting monomial B{n}
% retains its original scale. Eq. 7.18 in the first edition of
% IK's book omits this normalisation.
%
% Note: these are expensive tables, a disk cache is created and
%       used automatically.
%
% sarbojoy.das@weizmann.ac.il
% ilya.kuprov@weizmann.ac.il
%
% <https://spindynamics.org/wiki/index.php?title=bos_product_table.m>

function [product_table_left,...
          product_table_right]=bos_product_table(nlevels)

% Check consistency
grumble(nlevels);

% Generate cache record name
own_path=mfilename('fullpath');
own_path=own_path(1:(end-17));
table_file=[own_path 'bos_product_table_' ...
            num2str(nlevels) '.mat'];

% Ignore tables built before reorthogonalisation
if exist(table_file,'file')&&ismember('reorthogonalised',who('-file',table_file))
    
    % Lift data from the cache if the file is already available
    load(table_file,'product_table_left','product_table_right');
    
else
    
    % Orthogonalised bosonic monomials
    B=boson_ortho(nlevels);

    % Precompute norms
    norms=zeros(nlevels^2,1);
    for n=1:nlevels^2
        norms(n)=sqrt(hdot(B{n},B{n}));
    end
    
    % Preallocate OBM product tables
    product_table_left= zeros(nlevels^2,nlevels^2,nlevels^2);
    product_table_right=zeros(nlevels^2,nlevels^2,nlevels^2);

    % Populate product tables
    for k=1:nlevels^2

        % Loop over the input basis states
        for m=1:nlevels^2

            % Project both multiplication orders onto the output state
            for n=1:nlevels^2

                % Left product action
                product_table_left(n,m,k)= norms(n)*hdot((B{k}/norms(k)),...
                                                         (B{n}/norms(n))*...
                                                         (B{m}/norms(m)));

                % Right product action
                product_table_right(n,m,k)=norms(n)*hdot((B{k}/norms(k)),...
                                                         (B{m}/norms(m))*...
                                                         (B{n}/norms(n)));

            end

        end

    end

    % Try to save a cache record, but do not insist
    try
        reorthogonalised=true;
        save(table_file,'product_table_left',...
                        'product_table_right','reorthogonalised','-v7.3'); drawnow;
    catch
        warning('Spinach directory appears to be write-protected');
    end

end

end

% Consistency enforcement
function grumble(nlevels)
if (~isnumeric(nlevels))||(~isreal(nlevels))||...
   (~isscalar(nlevels))||(nlevels<1)||(mod(nlevels,1)~=0)
    error('nlevels must be a positive integer.');
end
end

% Rage Against the Machine [a rock band] never specified
% what type of machine they were furious with, but I rec-
% kon it was probably a printer.
%
% John Moynes

