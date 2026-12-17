function arcs = arc(pd)
    arcs = cell(size(pd,2),1);
    arcnum = 1;
    segments = cell(3,size(pd,2));
    for i = 1:size(pd,2)
        cross = pd(:,i);
        segments(:,i) = {[cross(1)]; sort([cross(2),cross(4)]); [cross(3)]};
    end
    notfull = 1;
    while notfull
        for id = 1:size(pd,2)-1
            for i = 1:3
                loop = segments{i,id};
                if isempty(loop) == 0
                    segments(i,id) = {[]};
                    notfin = 1;
                    while notfin
                        for j = 1:size(pd,2)
                            segment = segments(:,j);
                            for k = 1:3
                                edge = segment{k};
                                if isempty(edge) == 0
                                    [loop,in] = add(edge,loop);
                                    if in
                                        segments(k,j) = {[]};
                                    end
                                end
                            end
                        end
                        if mod(size(loop,2),2) == 0
                            notfin = 0;
                        end
                    end
                    arcs{arcnum} = {loop};
                    arcnum = arcnum +1;
                end
            end
            if isempty(arcs{end}) == 0
                notfull = 0;
                break
            end
        end
    end
end


function [loop,in] = add(edge, loop)
    a = loop(1);
    b = loop(end);
    in = 1;
    if size(edge,2) == 2
        if edge(1) == a
            loop = [edge(2),edge(1), loop];
        elseif edge(2) == a
            loop = [edge(1),edge(2), loop];
        elseif edge(1) == b
            loop = [loop, edge(1),edge(2)];
        elseif edge(2) == b
            loop = [loop, edge(2),edge(1)];
        else
            in = 0;
        end
    else
        if edge(1) == a
            loop = [edge(1),loop];
        elseif edge(1) == b
            loop = [loop, edge(1)];
        else
            in = 0;
        end
    end

end


function A = colourMat(arcs,pd)
    A = zeros(size(pd,2));
    for i = 1:size(pd,2)
        cross = pd(:,i);
        [edge1, edge2, edge3] = deal(cross(1),[cross(2),cross(4)],cross(3));
        for j = 1:size(pd,2)
            arc = arcs{j};
            arc = cell2mat(arc);
            arc = sort(arc);
            if isbetween(edge1, arc(1), arc(end))
                A(i,j) = 1;
            end
            if isbetween(edge2(1), arc(1), arc(end))
                A(i,j) = -2;
            end
            if isbetween(edge3, arc(1), arc(end))
                A(i,j) = 1;
            end
        end
    end
    A(:,1) = [];
    A(end,:) = [];
end



trefoil = [2 4 6;5 1 3;3 5 1;6 2 4];
figure8 = [4 8 6 2;2 6 3 7;5 1 7 3;1 5 4 8];
whitehead = [2 4 6 8 10;5 8 9 4 1;3 1 7 9 5;6 7 10 3 2];
hopf = [2,3;4,1;1,4;3,2];
solomon = [6 8 2 4;1 3 5 7;7 5 3 1;2 4 6 8];
millerInst = [1 3 5 7 9 11;9 10 3 1 4 7;2 4 6 8 10 12;8 11 2 12 5 6];

notAlternating = [10 23 3 4 5 18 32 38 24 11 12 13 39 28 6 34 40 35 14 15 42;2 3 37 17 30 31 19 20 21 22 25 27 28 33 30 7 8 42 9 36 17;11 24 4 5 6 19 33 39 25 12 13 14 40 29 7 35 41 36 15 16 37;1 2 38 18 31 32 20 21 22 1 26 26 27 34 29 8 9 41 10 23 16];

pd = whitehead;

arcs = arc(pd);

A = colourMat(arcs,pd);
determinant = abs(det(A))


