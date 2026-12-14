% Orienting potential coefficients for the SLE module. Computes the ex-
% pansion coefficients of the potential-dependent part of the symmetri-
% sed rotational diffusion operator in the Wigner functions D[L,0,K] of
% the molecular frame orientation. Syntax:
%
%          xlk=sle_xlk(pot_order,pot_rank,pot_proj,pot_coef,tau_c)
%
% Parameters:
%
%     pot_order  - maximum rank of the Wigner 3j symbols and of the out-
%                  put coefficients, must be 2*max(pot_rank)
%
%     pot_rank   - row vector of the ranks L of the potential terms,
%                  even integers not smaller than 2
%
%     pot_proj   - row vector of the projections K of the potential
%                  terms, even integers with 0<=K<=L
%
%     pot_coef   - row vector of the real coefficients c(L,K) of the
%                  potential terms, the reduced potential is
%
%                  u(Omega)/kT=-sum[c(L,K)*D(L,0,K)(Omega)]
%
%                  where the sum includes every listed term and, for
%                  K>0, its partner (L,-K) with c(L,-K)=c(L,K), which
%                  makes the potential real (Potential.cpp of Orthos
%                  uses the same convention). The equilibrium distri-
%                  bution of the orientation is proportional to
%                  exp(-u/kT)
%
%     tau_c      - rotational correlation time (seconds) as scalar,
%                  or a symmetric positive definite 3x3 correlation
%                  time tensor in the molecular frame, the diffusion
%                  tensor is inv(6*tau_c)
%
% Outputs:
%
%     xlk        - cell array with one element per even rank L=0,2,4,
%                  ...,pot_order, element n corresponds to L=2*(n-1)
%                  and is a column vector with 2*L+1 complex elements
%                  X(L,K), ordered by descending K, so that the K-th
%                  element is at position L+1-K. They are the expan-
%                  sion coefficients of the multiplicative operator
%
%                  W(Omega)=sum[X(L,K)*D(L,0,K)(Omega)]
%
%                  that is added to the rotational diffusion operator
%                  with body-fixed rotation generators J(k) and tensor
%                  D(j,k) to make it symmetric with respect to the
%                  equilibrium distribution P=exp(-u/kT):
%
%                  Gamma=sum[D(j,k)*J(j)*J(k)]+W
%
%                  W=sum[D(j,k)*(R(j)u*R(k)u/4-R(j)R(k)u/2)]
%
%                  where R(k) are the derivatives with respect to the
%                  rotation about the molecular frame axis k and u is
%                  the reduced potential. The coefficients are the sum
%                  of a part linear in c(L,K) and a part quadratic in
%                  c(L,K) made of pairs of potential terms coupled by
%                  Wigner 3j symbols. They obey the reality condition
%                  X(L,-K)=((-1)^K)*conj(X(L,K))
%
% Note: Wigner 3j symbols are tabulated once for the requested order
%       and kept on disk in the kernel/cache directory in the file
%       sle_3j_order_<pot_order>.mat, the same way sle_operators.m
%       keeps its operators. Each coefficient set is computed once
%       for a given diffusion tensor and potential and stored in the
%       same directory in the file sle_xlk_<hash>.mat, where the hash
%       is computed from the order, the potential terms, and the dif-
%       fusion tensor. Coefficients are computed for K>=0 and the K<0
%       coefficients are obtained from the reality condition.
%
% Note: cache files in kernel/cache are not touched by wipe_cache.m,
%       which only cleans the scratch directory; delete them manually
%       if the 3j symbol convention is ever changed.
%
% <https://spindynamics.org/wiki/index.php?title=sle_xlk.m>
%
% Alexey Bogdanov

function xlk=sle_xlk(pot_order,pot_rank,pot_proj,pot_coef,tau_c)

% Check consistency
grumble(pot_order,pot_rank,pot_proj,pot_coef,tau_c);

% Keep integer indices from rounding fractional coefficients in the cache key
pot_order=double(pot_order);
pot_rank=double(pot_rank);
pot_proj=double(pot_proj);
pot_coef=double(pot_coef);
tau_c=double(tau_c);

% Get the molecular frame diffusion tensor
if isscalar(tau_c)
    tau_c=tau_c*eye(3);
end
dten=inv(6*tau_c);

% Sort the potential terms to make the cache key independent of their order
pot_list=sortrows([pot_rank' pot_proj' pot_coef']);

% Generate cache record names
own_path=[fileparts(mfilename('fullpath')) filesep];
cache_file=[own_path 'sle_xlk_' md5_hash({pot_order,pot_list,dten}) '.mat'];
table_file=[own_path 'sle_3j_order_' num2str(pot_order) '.mat'];

% Check the cache
xlk=read_record(cache_file,'xlk');
if isempty(xlk)

    % Get the maximum rank of the potential terms
    rank_max=pot_order/2;

    % Check the Wigner 3j symbol cache
    w3j=read_record(table_file,'w3j');
    if isempty(w3j)

        % Preallocate the table, indices are L1/2+1, L2/2+1, L/2+1, rank_max+1-K1, rank_max+1-K2
        w3j=zeros(rank_max/2+1,rank_max/2+1,pot_order/2+1,2*rank_max+1,2*rank_max+1);

        % Tabulate the symbols (L1 L2 L; K1 K2 -K1-K2) for all allowed rank triplets
        for rank_1=0:2:rank_max
            for rank_2=0:2:rank_max
                for rank_3=abs(rank_1-rank_2):2:(rank_1+rank_2)
                    for proj_1=-rank_1:rank_1
                        for proj_2=-rank_2:rank_2
                            if abs(proj_1+proj_2)<=rank_3
                                w3j(rank_1/2+1,rank_2/2+1,rank_3/2+1,rank_max+1-proj_1,rank_max+1-proj_2)=...
                                    wigner_3j(rank_1,proj_1,rank_2,proj_2,rank_3,-(proj_1+proj_2));
                            end
                        end
                    end
                end
            end
        end

        % Publish only a complete cache record
        write_record(table_file,'w3j',w3j);

    end

    % Preallocate the coefficients
    xlk=cell(1,pot_order/2+1);
    for n=1:numel(xlk)
        xlk{n}=zeros(4*(n-1)+1,1);
    end

    % Get the distinct ranks of the potential terms
    pot_ranks=unique(pot_rank);
    gen_vecs=cell(1,rank_max/2+1);

    % Get the part linear in the potential and the images of the potential under the rotation generators
    for ten_rank=pot_ranks

        % Get the rotation generators of the potential rank
        spin_ops=pauli(2*ten_rank+1);
        rot_gens={spin_ops.x,spin_ops.y,spin_ops.z};

        % Assemble the coefficient vector with K descending and the (L,-K) partners included
        coef_vec=zeros(2*ten_rank+1,1);
        for k=find(pot_rank==ten_rank)
            coef_vec(ten_rank+1-pot_proj(k))=pot_coef(k);
            coef_vec(ten_rank+1+pot_proj(k))=pot_coef(k);
        end

        % Apply the rotation generators to the potential
        gen_vecs{ten_rank/2+1}=[rot_gens{1}*coef_vec rot_gens{2}*coef_vec rot_gens{3}*coef_vec];

        % Add the part linear in the potential
        for j=1:3
            for k=1:3
                xlk{ten_rank/2+1}=xlk{ten_rank/2+1}-0.5*dten(j,k)*(rot_gens{j}*(rot_gens{k}*coef_vec));
            end
        end

    end

    % Add the part quadratic in the potential for K>=0
    for rank_1=pot_ranks

        % Loop over the second potential rank
        for rank_2=pot_ranks

            % Contract the generator images with the diffusion tensor
            prod_mat=zeros(2*rank_1+1,2*rank_2+1);
            for j=1:3
                for k=1:3
                    prod_mat=prod_mat+dten(j,k)*(gen_vecs{rank_1/2+1}(:,j)*gen_vecs{rank_2/2+1}(:,k).');
                end
            end

            % Couple the potential terms into every rank allowed by the triangle rule
            for rank_3=abs(rank_1-rank_2):2:(rank_1+rank_2)
                for proj_1=-rank_1:rank_1
                    for proj_2=-rank_2:rank_2
                        proj_3=proj_1+proj_2;
                        if (proj_3>=0)&&(proj_3<=rank_3)
                            xlk{rank_3/2+1}(rank_3+1-proj_3)=xlk{rank_3/2+1}(rank_3+1-proj_3)-...
                                0.25*(2*rank_3+1)*(-1)^proj_3*...
                                w3j(rank_1/2+1,rank_2/2+1,rank_3/2+1,rank_max+1,rank_max+1)*...
                                w3j(rank_1/2+1,rank_2/2+1,rank_3/2+1,rank_max+1-proj_1,rank_max+1-proj_2)*...
                                prod_mat(rank_1+1-proj_1,rank_2+1-proj_2);
                        end
                    end
                end
            end

        end

    end

    % Get the K<0 coefficients from the K>=0 ones using the reality condition
    for n=1:numel(xlk)
        for k=1:(4*(n-1))/2
            xlk{n}(2*(n-1)+1+k)=((-1)^k)*conj(xlk{n}(2*(n-1)+1-k));
        end
    end

    % Publish only a complete cache record
    write_record(cache_file,'xlk',xlk);

end

end

% Treat an unreadable optional cache as a miss
function data=read_record(file,name)
data=[];
if isfile(file)
    try
        record=load(file,name);
        data=record.(name);
    catch
        warning('unreadable SLE cache record: %s',file);
    end
end
end

% Keep incomplete records out of concurrent calculations
function write_record(file,name,data)
temp_file=[tempname(fileparts(file)) '.mat'];
try
    record.(name)=data;
    save(temp_file,'-struct','record','-v7.3');
    movefile(temp_file,file,'f');
catch
    if isfile(temp_file), delete(temp_file); end
    warning('unable to store SLE cache record: %s',file);
end
end

% Consistency enforcement
function grumble(pot_order,pot_rank,pot_proj,pot_coef,tau_c)
if (~isnumeric(pot_order))||(~isreal(pot_order))||(~isscalar(pot_order))||...
   (pot_order<4)||(mod(pot_order,4)~=0)
    error('pot_order must be a real positive integer divisible by four.');
end
if (~isnumeric(pot_rank))||(~isreal(pot_rank))||isempty(pot_rank)||(~isrow(pot_rank))||...
   any(mod(pot_rank,2)~=0)||any(pot_rank<2)
    error('pot_rank must be a row vector of even integers not smaller than 2.');
end
if 2*max(pot_rank)~=pot_order
    error('pot_order must be equal to twice the largest element of pot_rank.');
end
if (~isnumeric(pot_proj))||(~isreal(pot_proj))||(~isrow(pot_proj))||...
   (numel(pot_proj)~=numel(pot_rank))||any(mod(pot_proj,2)~=0)||...
   any(pot_proj<0)||any(pot_proj>pot_rank)
    error('pot_proj must be a row vector of even integers, one per potential term, with 0<=K<=L.');
end
if (~isnumeric(pot_coef))||(~isreal(pot_coef))||(~isrow(pot_coef))||...
   (numel(pot_coef)~=numel(pot_rank))||(~all(isfinite(pot_coef)))
    error('pot_coef must be a row vector of finite real numbers, one per potential term.');
end
if size(unique([double(pot_rank') double(pot_proj')],'rows'),1)~=numel(pot_rank)
    error('each combination of L and K can only appear once in the potential.');
end
if (~isnumeric(tau_c))||(~isreal(tau_c))||...
   (~isscalar(tau_c)&&~isequal(size(tau_c),[3 3]))||any(~isfinite(tau_c),'all')
    error('tau_c must be a real scalar or a real 3x3 matrix.');
end
if isscalar(tau_c)&&(tau_c<=0)
    error('tau_c must be positive.');
end
if (numel(tau_c)==9)&&((norm(tau_c-tau_c','fro')>1e-12*norm(tau_c,'fro'))||...
                       any(eig((tau_c+tau_c')/2)<=0))
    error('3x3 tau_c must be symmetric positive definite.');
end
end

% The first principle is that you must not fool yourself - and you
% are the easiest person to fool.
%
% Richard P. Feynman

