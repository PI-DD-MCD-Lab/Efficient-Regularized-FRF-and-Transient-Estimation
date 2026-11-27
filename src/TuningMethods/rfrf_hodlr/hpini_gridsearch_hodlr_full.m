function [hpini, obj]  = hpini_gridsearch_hodlr_full(HPgrid, Ut, Yt, omg, Nmin, tol, hpest_info, kernel_type, bandinfo)
hpest_method = hpest_info{1};
sigsqr_true = hpest_info{2};

c1 = HPgrid(:,1);
c2 = HPgrid(:,2);
alpha = HPgrid(:,3);
beta = HPgrid(:,4);
if strcmp(hpest_method,'GML') || strcmp(hpest_method, 'SURE') || strcmp(hpest_method, 'GCV')
    Lc1 = length(c1);
    Lc2 = length(c2);
    Lalpha = length(alpha);
    Lbeta = length(beta);
   
    obj = zeros(Lc1, Lc2, Lalpha, Lbeta);
    for nc1 = 1:Lc1
        for nc2 = 1:Lc2
            for nalpha = 1:Lalpha
                for nbeta = 1:Lbeta
                    hpstart = [c1(nc1) c2(nc2) alpha(nalpha) beta(nbeta)]';
                    switch hpest_method
                        case 'GML'
                            obj(nc1, nc2, nalpha, nbeta) = hyperest_hodlr_gmle(Ut, Yt, omg, hpstart, Nmin, tol, kernel_type, bandinfo);
                        case 'SURE'
                            obj(nc1, nc2, nalpha, nbeta) = hyperest_hodlr_sure(Ut, Yt, omg, hpstart, Nmin, tol, kernel_type, sigsqr_true, bandinfo);
                        case 'GCV'
                            obj(nc1, nc2, nalpha, nbeta, nsigsqr) = hyperest_hodlr_gcv(Ut, Yt, omg, hpstart, Nmin, tol, kernel_type, bandinfo);
                    end
                end
            end
        end
    end
    [~, indx] = min(obj(:));
    [indc1, indc2, indalpha, indbeta] = ind2sub([nc1 nc2 nalpha nbeta],indx);
    hpini = [c1(indc1) c2(indc2) alpha(indalpha) beta(indbeta)]';
else
    sigsqr = HPgrid(:,5);
    Lc1 = length(c1);
    Lc2 = length(c2);
    Lalpha = length(alpha);
    Lbeta = length(beta);
    Lsigsqr = length(sigsqr);


    obj = zeros(Lc1, Lc2, Lalpha, Lbeta, Lsigsqr);
    for nc1 = 1:Lc1
        for nc2 = 1:Lc2
            for nalpha = 1:Lalpha
                for nbeta = 1:Lbeta
                    for nsigsqr = 1:Lsigsqr
                        hpstart = [c1(nc1) c2(nc2) alpha(nalpha) beta(nbeta) sigsqr(nsigsqr)]';
                        switch hpest_method
                            case 'EB'
                                obj(nc1, nc2, nalpha, nbeta, nsigsqr) = hyperest_hodlr_eb(Ut, Yt, omg, hpstart, Nmin, tol, kernel_type, bandinfo);
                         end
                    end 
                end
            end
        end
    end
    [~, indx] = min(obj(:));
    [indc1, indc2, indalpha, indbeta, indsigsqr] = ind2sub([nc1 nc2 nalpha nbeta nsigsqr],indx);
    hpini = [c1(indc1) c2(indc2) alpha(indalpha) beta(indbeta) sigsqr(indsigsqr)]';
end
end