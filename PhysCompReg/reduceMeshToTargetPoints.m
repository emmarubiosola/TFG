function meshOut = reduceMeshToTargetPoints(meshIn, targetNumPoints)
%REDUCEMESHTOTARGETPOINTS Reduce a mesh to approximately targetNumPoints.
%
% Supports:
%   - triangulation objects
%   - structs with fields faces / vertices
%   - structs with fields ConnectivityList / Points
%
% The output preserves the input format when possible.

    arguments
        meshIn
        targetNumPoints (1,1) double {mustBePositive, mustBeInteger}
    end

    %% Extract faces and vertices

    inputType = "";

    if isa(meshIn, 'triangulation')
        faces = meshIn.ConnectivityList;
        vertices = meshIn.Points;
        inputType = "triangulation";

    elseif isstruct(meshIn)
        if isfield(meshIn, 'faces') && isfield(meshIn, 'vertices')
            faces = meshIn.faces;
            vertices = meshIn.vertices;
            inputType = "faces_vertices_struct";

        elseif isfield(meshIn, 'ConnectivityList') && isfield(meshIn, 'Points')
            faces = meshIn.ConnectivityList;
            vertices = meshIn.Points;
            inputType = "connectivity_points_struct";

        else
            error(['Unrecognized mesh struct. Expected fields faces/vertices ', ...
                   'or ConnectivityList/Points.']);
        end

    else
        error(['Unsupported input type. Use a triangulation object or a struct ', ...
               'with faces/vertices or ConnectivityList/Points.']);
    end

    %% Reduce mesh if needed

    nVertices = size(vertices, 1);

    if nVertices <= targetNumPoints
        meshOut = meshIn;
        return;
    end

    keepFraction = targetNumPoints / nVertices;

    [facesR, verticesR] = reducepatch(faces, vertices, keepFraction);

    %% Rebuild output in the original format

    switch inputType
        case "triangulation"
            meshOut = triangulation(facesR, verticesR);

        case "faces_vertices_struct"
            meshOut = meshIn;
            meshOut.faces = facesR;
            meshOut.vertices = verticesR;

        case "connectivity_points_struct"
            meshOut = meshIn;
            meshOut.ConnectivityList = facesR;
            meshOut.Points = verticesR;
    end
end