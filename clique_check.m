clear
close all;
cliques = cell(10,1);

for i = 1:10
    if i~=1
        cliques{i} = [5 * (i-1)];
    end
    for j=1:5
        cliques{i} = [cliques{i}, 5 * (i-1) + j];
    end
end

disp('極大クリーク:');
for i = 1:length(cliques)
    disp(cliques{i});
end