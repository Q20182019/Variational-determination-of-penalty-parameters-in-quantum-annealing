function [realizations] = graph_realizations(n_graph)

if n_graph == 6
    realizations = 2;
elseif n_graph == 8
    realizations = 5;
elseif n_graph == 10
    realizations = 40;
elseif n_graph == 12
    realizations = 40;
elseif n_graph == 14
    realizations = 40;
elseif n_graph == 16
    realizations = 40;
end

end
