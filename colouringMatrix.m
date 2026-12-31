function arcs = arc(pd)
    %Creates a cell for the eventual arcs
    arcs = cell(size(pd,2),1);
    arcnum = 1;
    %Creates a cell for the components/segments of each crossing
    segments = cell(3,size(pd,2));
    for i = 1:size(pd,2)
        %Takes each crossing in the PD and splits it into the 3 components
        cross = pd(:,i);
        segments(:,i) = {[cross(1)]; sort([cross(2),cross(4)]); [cross(3)]};
    end
    notfull = 1;
    while notfull
        for id = 1:size(pd,2)     %Loops through each crossing
            for i = 1:3             %Loops through the components in each crossing
                loop = segments{i,id};  %Creates a new 'loop' (arc) from one of these components
                if isempty(loop) == 0
                    segments(i,id) = {[]};  %Removes the segment once it is part of a loop (arc)
                    notfin = 1;
                    while notfin
                        %Loops through each segment and looks for and
                        %adds segments with matching start/end points to
                        %loop (arc)
                        for j = 1:size(pd,2)     
                            segment = segments(:,j);
                            for k = 1:3
                                edge = segment{k};
                                if isempty(edge) == 0
                                    [loop,in] = add(edge,loop); %Uses add function to add these segments
                                    if in
                                        segments(k,j) = {[]}; %Removes a segment from the cell if added
                                    end
                                end
                            end
                        end
                        if mod(size(loop,2),2) == 0
                            complete = 1;
                            for p = 1:size(loop,2)
                                num = sum((loop == loop(p)),2);
                                if num < 2
                                    complete = 0;
                                end
                            end
                            if complete
                                notfin = 0;
                            end
                        end
                    end
                    arcs{arcnum} = {loop}; %Adds finished loop (arc) to arcs cell
                    arcnum = arcnum +1;
                end
            end
            if isempty(arcs{end}) == 0  %Finishes loop if the arcs cell is full
                notfull = 0;
                break
            end
        end
    end
end


function [loop,in] = add(edge, loop)    %Adds segments to the correct arcs
    a = loop(1);
    b = loop(end);
    in = 1;
    if size(edge,2) == 2    %Checks if the segment is of length 2
        if edge(1) == a
            loop = [edge(2),edge(1), loop];
        elseif edge(2) == a
            loop = [edge(1),edge(2), loop];
        elseif edge(1) == b
            loop = [loop, edge(1),edge(2)];
        elseif edge(2) == b
            loop = [loop, edge(2),edge(1)];
        else
            in = 0;     %Returns 0 if the segment is not in this arc
        end
    else    %Runs if the segment is of length 1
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
    A = zeros(size(pd,2));  %The full matrix
    for i = 1:size(pd,2)    %Loops through the crossing
        cross = pd(:,i);
        [edge1, edge2, edge3] = deal(cross(1),[cross(2),cross(4)],cross(3));
        for j = 1:size(pd,2)    %Loops through the arcs
            arc = arcs{j};
            arc = cell2mat(arc);

            %Checks each edge for whether they are part of the arc. If so a
            %1 or -2 is added to the correct part of the matrix (-2 for
            %overcrossings and 1 for undercrossings)

            if ismember(edge1, arc)
                A(i,j) = A(i,j)+1;
            end
            if ismember(edge2(1), arc)
                A(i,j) = A(i,j)-2;
            end
            if ismember(edge3, arc)
                A(i,j) = A(i,j)+1;
            end
        end
    end
    %A
    A(:,1) = [];
    A(end,:) = [];
end



trefoil = [2 4 6;5 1 3;3 5 1;6 2 4];
figure8 = [4 8 6 2;2 6 3 7;5 1 7 3;1 5 4 8];
whitehead = [2 4 6 8 10;5 8 9 4 1;3 1 7 9 5;6 7 10 3 2];
hopf = [2,3;4,1;1,4;3,2];
solomon = [6 8 2 4;1 3 5 7;7 5 3 1;2 4 6 8];
millerInst = [1 3 5 7 9 11;9 10 3 1 4 7;2 4 6 8 10 12;8 11 2 12 5 6];
cinquefoil = [1 7 3 9 5;6 2 8 4 10;2 8 4 10 6;7 3 9 5 1];
sixThree = [1 7 11 3 9 5;6 2 9 12 5 11;2 8 12 4 10 6;7 3 8 1 4 10];
sevenThree = [8 2 10 4 12 15 13 7;2 10 4 12 6 7 16 15;9 3 11 5 13 16 14 8;1 9 3 11 5 6 1 14]; 
sevenFour = [10 2 17 3 13 5 8 6 16;2 12 13 18 5 15 16 9 8;11 3 18 4 14 6 9 7 17;1 11 12 1 4 14 15 10 7]; %[6 10 14 8 12 2 4;2 4 8 14 6 10 12;7 11 1 9 13 3 5;1 3 7 13 5 9 11];
tenThirtyFour = [12 2 14 23 15 5 10 6 18 22 8 20;2 14 4 5 24 17 18 11 21 8 19 9;13 3 15 24 16 6 11 7 19 23 9 21;1 13 3 4 1 16 17 12 22 7 20 10];

%check = [6 3 2;2 4 6;3 4 1;1 5 5];
%check = [8 4 2 5;4 2 8 6;1 5 3 6;3 1 7 7];
check = [3 9 8 1 7;10 4 6 6 2;4 10 9 2 8;1 5 5 7 3];

K11n1 = [10 23 3 4 5 38 18 31 24 11 25 33 26 14 6 20 27 34 21 35 29;2 3 30 37 16 17 39 40 41 42 32 13 14 19 16 7 8 9 29 22 37;11 24 4 5 6 39 19 32 25 12 26 34 27 15 7 21 28 35 22 36 30;1 2 31 38 17 18 40 41 42 1 33 12 13 20 15 8 9 10 28 23 36];
%K11n1 = [4 8 10 14 2 11 13 6 17 19 21;2 3 6 7 9 16 20 15 22 12 18;5 9 11 15 3 12 14 7 18 20 22;1 4 5 8 10 17 21 16 1 13 19];
K11n2 = [10 23 30 37 5 17 39 40 24 11 25 33 26 19 6 7 27 34 21 35 29;2 3 4 5 16 39 19 32 41 42 32 13 14 15 16 21 8 9 29 22 37;11 24 31 38 6 18 40 41 25 12 26 34 27 20 7 8 28 35 22 36 30;1 2 3 4 17 38 18 31 42 1 33 12 13 14 15 20 9 10 28 23 36];

L11n455101 = [11 21 29 4 8 9 12 23 32 24 5 16 25 18 26 19 28;2 3 4 7 31 23 10 31 14 15 16 7 17 34 29 27 20;12 22 30 5 9 10 13 24 33 25 6 17 26 19 27 20 21;1 2 3 8 30 22 1 32 13 14 15 6 18 33 34 28 11];
L11n458110 = [9 2 3 4 15 20 17 11 25 5 26 22 8;2 19 23 14 25 16 11 21 13 14 6 7 9;10 3 4 5 16 21 18 12 26 6 23 19 1;1 20 24 15 24 17 10 22 12 13 7 8 18];
L11n459111 = [13 6 18 19 2 15 7 23 9 10 11 4;6 17 15 2 21 22 23 9 17 13 4 5;14 7 19 20 3 16 8 24 10 11 12 1;5 18 14 1 20 21 22 8 24 16 3 12];

pd = L11n455101;

arcs = arc(pd);

A = colourMat(arcs,pd);
determinant = abs(det(A))


