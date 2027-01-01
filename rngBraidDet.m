%Generates random braids by stipulating braid word length and max strand
function b = randBraid(l,max)
    b = randi(max,1,l);
    mini = min(abs(b));
    b = b-mini+1;
    for i = 1:l
        b(i) = b(i)*(-1)^randi([1,2]); %randomizes under and over crossings
    end
end

function pd = br2pd(B)
% setup
n = size(B,2);
% Our pd representation
pd = zeros(4,n);
% starting strand
strand = 1;
% The strands we have started on
strandsStarted = [];
% Label for the pd
label = 1;
% The different components of the link
linkComps = [1;0];
% Stops iterating once all crossings have been filled
while label <= 2*n
    strandsStarted = [strandsStarted, strand];

    % Loops round the braid name
    for i = 1:n

        % Checks if the braid number affects the strand we are on
        if (strand == abs(B(i)))

            % Checks the sign of the crossing
            if B(i) > 0

                %Uses the replace function to add to the pd
                [pd(2,i), ~, fin] = replace(label+1, pd(2,i));
                [pd(4,i), label, fin] = replace(label, pd(4,i));

                % fin checks to see if we've already labeled the pd
                % and if so stops the for loop so we can begin a new
                % component
                if fin
                    break
                end
                % Changes the strand number depending on the crossing
                strand = strand + 1;

            else
                [pd(3,i), ~, fin] = replace(label+1, pd(3,i));
                [pd(1,i), label,fin] = replace(label, pd(1,i));
                if fin
                    break
                end
                strand = strand + 1;
            end

        elseif (strand == abs(B(i))+1)

            if B(i) > 0
                [pd(3,i), ~, fin] = replace(label + 1, pd(3,i));
                [pd(1,i), label, fin] = replace(label, pd(1,i));
                if fin
                    break
                end
                strand = strand - 1;

            else
                [pd(4,i), ~, fin] = replace(label + 1, pd(4,i));
                [pd(2,i), label, fin] = replace(label, pd(2,i));
                if fin
                    break
                end
                strand = strand - 1;
            end

        end

    end

    % Checks to see if we are moving to a new link component
    if fin
        fin = 0;

        % Adds to the end label to the link component matrix
        linkComps(2,end) = label;
        % Swaps all values in pd with the current label to the first label
        % in our link component
        id = (pd == label);
        pd(id) = linkComps(1,end);
        linkComps = [linkComps,[label;0]];

        % Goes through the possible strands of the braid and chooses one we
        % haven't started on
        for j = 1:max(abs(B)+1)
            if ismember(strandsStarted,j) == 0
                if sum(ismember(abs(B),j)) > 0 | sum(ismember(abs(B),j-1)) > 0
                    strand = j;
                    break
                end
            end
        end
    end
end

%Swaps our last label in the pd since it is missed off
id = (pd == label);
pd(id) = linkComps(1,end);

end


function [pd, label,fin] = replace(label, pd)
fin = 0;

% Checks to see if the crossing has already been labeled. If it has fin is
% updated. Otherwise the function changes the crossing label.
if pd == 0
    pd = label;
    label = label + 1;
else
    fin = 1;
end
end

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

%Finds the average determinant of a set of randomly generated braids of
%certain length
function avDet = meanDet(l,max,num)
    determinants = zeros(1,num);
    braids = zeros(num,l);
    %Creates random braids
    for i = 1:num
        braids(i,:) = randBraid(l,max);
    end
    %Finds the determinants of these braids
    for i = 1:num
        braid = braids(i,:);
        pd = br2pd(braid);
        arcs = arc(pd);
        A = colourMat(arcs,pd);
        determinants(i) = abs(det(A));
    end
    %Outputs the mean determinant
    avDet = sum(determinants)/num;
end

x = [1:20];
y = arrayfun(@(x) meanDet(x,3,10),x);

plot(x,y,'LineWidth',2)