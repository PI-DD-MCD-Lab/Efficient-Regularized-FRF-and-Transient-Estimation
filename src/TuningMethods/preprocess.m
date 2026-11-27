function [data, sc_u, sc_y] = preprocess(data)
%data preprocessing: normalizing input and output

U = data(:,1);
Y = data(:,2);

sc_y = norm(Y);
sc_u = norm(U);

data = [U/sc_u, Y/sc_y];
end