function EstInfo = postprocess(EstInfo, sc_u, sc_y)
%estimation information postprocessing: recover the correct estimates

EstInfo.Yhat = sc_y*EstInfo.Yhat;
EstInfo.TFhat = sc_y/sc_u*EstInfo.TFhat;
EstInfo.Transthat = sc_y*EstInfo.Transthat;
EstInfo.sigsqr = sc_y^2*EstInfo.sigsqr;
end