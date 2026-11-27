classdef hodlr_kernel
    % This class tranforms the output kernel matrix whose off-diagonal block on the first level is
    % Hankel-cauchy like and the off-diagonal blocks on the rest level are
    % Toeplitz-Cauchy like, into HODLR form.
    properties
        % top and bottom blocks of the matrix.
        A11
        A22

        % Factorization of the upper triangular block as U12 * V12'
        U12
        V12

        % Factorization of the lower triangular block as U21 * V21'
        U21
        V21

        % Size of the matrix
        sz

        % Dense version of the matrix, if the size is smaller than the
        % minimum allowed block size.
        F
    end

    methods
        function obj = hodlr_kernel(hyper, omg, U, Nmin, tol, kernel_type, compression_type)

            if nargin == 0
                obj.F = [];
                obj.sz = [0 0];
                return;
            end
            alpha = hyper(3);
            beta = hyper(4);
            Nb = length(omg);
            if strcmp(kernel_type, 'CT')                               
                x = beta/2 + 1i*omg;
                h = 1./(alpha+x);                
            else
                x = exp(-beta/2-1i*omg);
                h = 1./(1-exp(-alpha)*x);
            end
            obj = build_hodlr_tree_atonce(Nb, Nmin);
            obj = create_h_matrix(obj, hyper, omg, x, h, U, Nmin, tol, kernel_type, compression_type);
            return
        end
    end

    methods (Access = private)

        function obj = create_h_matrix(obj, hyper, omg, x, h, U, Nmin, tol, kernel_type, compression_type)
            obj.A11 = create_h_matrix_rest_levels(obj, hyper, omg, x, h, U, Nmin, tol, kernel_type, compression_type);
            if strcmp(compression_type, 'SPRR')
                [obj.U12, obj.V12] = sRRQR_rs_full(x, -x, hyper(1), hyper(2), hyper(3), h, conj(h), U, conj(U), 'Hankel', tol, kernel_type);
            elseif strcmp(compression_type, 'Lanczos_fft')
                [obj.U12, obj.V12] = Lanczos_lrfft_hankel(hyper, x, h, U, tol, kernel_type);
            elseif strcmp(compression_type, 'svd_randomized')
                [obj.U12, obj.V12] = svd_randomized_hankel(hyper, x, h, U, tol, kernel_type);
            elseif strcmp(compression_type, 'hybrid')
                beta = hyper(4);
                omg1 = omg;
                omg2 = -omg;
                omg_max = abs(omg2(end)-omg2(1));
                num = abs(exp(1i*omg_max)-1);
                den = abs((2*exp(beta)-1)*exp(1i*omg_max)-1);
                zeta = num/den;
                if zeta <= exp(-1)
                    [obj.U12, obj.V12] = analytical_compression_off(hyper, zeta, omg1, omg2, h, conj(h), U, conj(U), tol);                   
                else
                    [obj.U12, obj.V12] = svd_randomized_hankel(hyper, x, h, U, tol, kernel_type);
                end
            end
            Nb = length(x);

            obj.A22 = holdr_conj(obj.A11);
            obj.sz = [2*Nb, 2*Nb];

            obj.U21 = obj.V12;
            obj.V21 = obj.U12;
            obj.F = [];
        end

        function obj = create_h_matrix_rest_levels(obj, hyper, omg, x, h, U, Nmin, tol, kernel_type, compression_type)
            if is_leafnode(obj)
                if strcmp(kernel_type,'CT')
                    obj.F = (2*hyper(3)./(x+x')+1).*(h*h').*(hyper(1)*(U*U')+hyper(2));
                else
                    ce = exp(-2*hyper(3));
                    obj.F = ((1-ce)./(1-x*x')+ce).*(h*h').*(hyper(1)*(U*U')+hyper(2));
                end
            else
                n1 = obj.A11.sz(1);
                n2 = obj.A22.sz(1);

                % Cauchy generators of the rest levels
                x1 = x(1:n1);
                x2 = x(n1+1:n1+n2);

                omg1 = omg(1:n1);
                omg2 = omg(n1+1:n1+n2);

                h1 = h(1:n1);
                h2 = h(n1+1:n1+n2);
                U1 = U(1:n1);
                U2 = U(n1+1:n1+n2);

                %create main diagonal blocks
                obj.A11 = create_h_matrix_rest_levels(obj.A11, hyper, omg1, x1, h1, U1, Nmin, tol, kernel_type, compression_type);
                obj.A22 = create_h_matrix_rest_levels(obj.A22, hyper, omg2, x2, h2, U2, Nmin, tol, kernel_type, compression_type);

                %create off diagonal blocks by fft-based Lanzcos algorithm
                if strcmp(compression_type, 'SPRR')
                    [obj.U12, obj.V12] = sRRQR_rs_full(x1, -conj(x2), hyper(1), hyper(2), hyper(3), h1, h2, U1, U2, 'Toeplitz', tol, kernel_type);
                elseif strcmp(compression_type, 'Lanczos_fft')
                    [obj.U12, obj.V12] = Lanczos_lrfft_toeplitz(hyper, x1, x2, h1, h2, U1, U2, Nmin, tol, kernel_type);
                elseif strcmp(compression_type, 'svd_randomized')
                    [obj.U12, obj.V12] = svd_randomized_toeplitz(hyper, x1, x2, h1, h2, U1, U2, tol, kernel_type);
                elseif strcmp(compression_type, 'hybrid')
                    beta = hyper(4);

                    omg_max = abs(omg2(end)-omg2(1));
                    num = abs(exp(1i*omg_max)-1);
                    den = abs((2*exp(beta)-1)*exp(1i*omg_max)-1);
                    zeta = num/den;
                    if zeta <= exp(-1)
                        [obj.U12, obj.V12] = analytical_compression_off(hyper, zeta, omg1, omg2, h1, h2, U1, U2, tol);
                    else
                        [obj.U12, obj.V12] = svd_randomized_toeplitz(hyper, x1, x2, h1, h2, U1, U2, tol, kernel_type);
                    end
                end
                obj.U21 = obj.V12;
                obj.V21 = obj.U12;
            end
        end

    end
end