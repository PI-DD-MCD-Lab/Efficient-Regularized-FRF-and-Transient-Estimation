function [hpini, num_cholfail] = hpini_gridsearch_hodlr(HPgrid, Ut, Yt, omg, Nmin, tol, hpest_info, kernel_type, bandinfo)
hpest_method = hpest_info{1};
sigsqr_true = hpest_info{2};
num_cholfail = 0;

c1 = HPgrid(:,1);
c2 = HPgrid(:,2);
alpha = HPgrid(:,3);
beta = HPgrid(:,4);
if strcmp(hpest_method,'GML') || strcmp(hpest_method, 'SURE') || strcmp(hpest_method, 'GCV')
    Lc1 = length(c1);
    Lc2 = length(c2);
    Lalpha = length(alpha);
    Lbeta = length(beta);
    hpini = [];
    obj_min = Inf;
    for nc1 = 1:Lc1
        for nc2 = 1:Lc2
            for nalpha = 1:Lalpha
                for nbeta = 1:Lbeta
                    hpstart = [c1(nc1) c2(nc2) alpha(nalpha) beta(nbeta)]';
                    switch hpest_method
                        case 'GML'
                            [obj, ~, ~, cholfail] = hyperest_hodlr_gmle(Ut, Yt, omg, hpstart, Nmin, tol, kernel_type, bandinfo);
                        case 'SURE'
                            [obj, ~, ~, cholfail] = hyperest_hodlr_sure(Ut, Yt, omg, hpstart, Nmin, tol, kernel_type, sigsqr_true, bandinfo);
                        case 'GCV'
                            [obj, ~, ~, cholfail] = hyperest_hodlr_gcv(Ut, Yt, omg, hpstart, Nmin, tol, kernel_type, bandinfo);
                    end
                    num_cholfail = num_cholfail + cholfail;
                    if obj < obj_min
                        obj_min = obj;
                        hpini = hpstart;
                    end

                end
            end
        end
    end
else
    sigsqr = HPgrid(:,5);
    Lc1 = length(c1);
    Lc2 = length(c2);
    Lalpha = length(alpha);
    Lbeta = length(beta);
    Lsigsqr = length(sigsqr);

    hpini = [];
    obj_min = Inf;
    for nc1 = 1:Lc1
        for nc2 = 1:Lc2
            for nalpha = 1:Lalpha
                for nbeta = 1:Lbeta
                    for nsigsqr = 1:Lsigsqr
                        hpstart = [c1(nc1) c2(nc2) alpha(nalpha) beta(nbeta) sigsqr(nsigsqr)]';
                        switch hpest_method
                            case 'EB'
                                [obj, ~, ~, cholfail] = hyperest_hodlr_eb(Ut, Yt, omg, hpstart, Nmin, tol, kernel_type, bandinfo);                           
                        end
                        num_cholfail = num_cholfail + cholfail;
                        if obj < obj_min
                            obj_min = obj;
                            hpini = hpstart;
                        end
                    end 
                end
            end
        end
    end
end
end