function hpini = hpini_multistart_hodlr(lb, ub, para, ratio, Ut, Yt, omg, Nmin, tol, hpest_info, kernel_type, bandinfo)
hpest_method = hpest_info{1};
sigsqr_true = hpest_info{2};

switch hpest_method
    case 'GML'
        fun = @(x)hyperest_hodlr_gmle(Ut, Yt, omg, x, Nmin, tol, kernel_type, bandinfo);        
    case 'EB'
        fun = @(x)hyperest_hodlr_eb(Ut, Yt, omg, x, Nmin, tol, kernel_type, bandinfo);
    case 'GCV'
        fun = @(x)hyperest_hodlr_gcv(Ut, Yt, omg, x, Nmin, tol, kernel_type, bandinfo);
    case 'SURE'
        fun = @(x)hyperest_hodlr_sure(Ut, Yt, omg, x, Nmin, tol, kernel_type, sigsqr_true, bandinfo);
    otherwise
        msg = 'This hyper-parameter estimation method is NOT supported!';
        error(msg);
end

ms = MultiStart('FunctionTolerance',1e-16,'UseParallel',para);
ms.StartPointsToRun='bounds';
ms.Display='off';
opts = optimoptions(@fmincon);
problem = createOptimProblem('fmincon','x0', (ub+lb)*0.5, 'objective',fun,'lb',lb,'ub',ub,'options',opts);

rng(1)
rs = RandomStartPointSet('NumStartPoints',ratio*length(ub));
% points = list(rs,problem);
hpini = run(ms,problem,rs);
% hpini = run(ms,problem,ratio*length(ub));
end