function adjacency = coulomb2Adjacency(loadedColoumb, atomicNumber)
%COULOMB2ADJACENCY Convert Coulomb matrix to binary adjacency matrix.
% Supports QM9 elements: H(1), C(6), N(7), O(8), F(9), S(16).
%
% Inputs:
%   loadedColoumb : [N x N x M] Coulomb matrices (padded with zeros)
%   atomicNumber  : [M x N] atomic numbers per molecule (padded with zeros)
%
% Output:
%   adjacency     : [N x N x M] binary adjacency matrices

%% Initialize variables
sz = size(loadedColoumb);
adjacency = zeros(sz, "like", loadedColoumb);
computedColoumb = zeros(sz, "like", loadedColoumb);

numofMolecules = sz(3);
tolerance = 2.8;   % keep your original tolerance

%% Compute Coulomb potential "template" based on typical bond lengths
for k = 1:numofMolecules
    Z = nonzeros(atomicNumber(k,:));
    numOfNodes = numel(Z);

    if numOfNodes < 2
        continue;
    end

    j = 1;
    Zj = Z(j);

    % stop when Zj <= 1 (padding or hydrogen-only tail in your original logic)
    while j < numOfNodes && Zj > 1
        i = j + 1;

        while i <= numOfNodes
            if loadedColoumb(i, j, k) > 2.1
                Zi = Z(i);

                % --- S (16) ---
                if Zj == 16 % Sulphur
                    if Zi == 1 % H-S
                        validIdx = find(loadedColoumb(i:numOfNodes, j, k) > 2.1) + (i - 1);
                        computedColoumb(validIdx, j, k) = iComputeColoumb(1, 16, 1.34);
                        computedColoumb(j, validIdx, k) = computedColoumb(validIdx, j, k);
                        i = numOfNodes + 1;

                    elseif Zi == 6 % C-S
                        computedColoumb(i, j, k) = iComputeColoumb(6, 16, 1.81);
                        computedColoumb(j, i, k) = computedColoumb(i, j, k);
                        i = i + 1;

                    elseif Zi == 7 % N-S
                        computedColoumb(i, j, k) = iComputeColoumb(7, 16, 1.68);
                        computedColoumb(j, i, k) = computedColoumb(i, j, k);
                        i = i + 1;

                    elseif Zi == 8 % O-S
                        computedColoumb(i, j, k) = iComputeColoumb(8, 16, 1.51);
                        computedColoumb(j, i, k) = computedColoumb(i, j, k);
                        i = i + 1;

                    elseif Zi == 9 % F-S (approx)
                        computedColoumb(i, j, k) = iComputeColoumb(9, 16, 1.58);
                        computedColoumb(j, i, k) = computedColoumb(i, j, k);
                        i = i + 1;

                    else % S-S
                        computedColoumb(i, j, k) = iComputeColoumb(16, 16, 2.04);
                        computedColoumb(j, i, k) = computedColoumb(i, j, k);
                        i = i + 1;
                    end

                % --- O (8) ---
                elseif Zj == 8 % Oxygen
                    if Zi == 1 % H-O
                        validIdx = find(loadedColoumb(i:numOfNodes, j, k) > 2.1) + (i - 1);
                        computedColoumb(validIdx, j, k) = iComputeColoumb(1, 8, 0.96);
                        computedColoumb(j, validIdx, k) = computedColoumb(validIdx, j, k);
                        i = numOfNodes + 1;

                    elseif Zi == 6 % C-O (avg single/double/triple-ish you used)
                        avgLen = (1.43 + 1.23 + 1.13) / 3;
                        computedColoumb(i, j, k) = iComputeColoumb(6, 8, avgLen);
                        computedColoumb(j, i, k) = computedColoumb(i, j, k);
                        i = i + 1;

                    elseif Zi == 7 % N-O
                        avgLen = (1.44 + 1.20 + 1.06) / 3;
                        computedColoumb(i, j, k) = iComputeColoumb(7, 8, avgLen);
                        computedColoumb(j, i, k) = computedColoumb(i, j, k);
                        i = i + 1;

                    elseif Zi == 9 % F-O (O-F)
                        computedColoumb(i, j, k) = iComputeColoumb(9, 8, 1.42);
                        computedColoumb(j, i, k) = computedColoumb(i, j, k);
                        i = i + 1;

                    else % O-O
                        avgLen = (1.48 + 1.21) / 2;
                        computedColoumb(i, j, k) = iComputeColoumb(8, 8, avgLen);
                        computedColoumb(j, i, k) = computedColoumb(i, j, k);
                        i = i + 1;
                    end

                % --- N (7) ---
                elseif Zj == 7 % Nitrogen
                    if Zi == 1 % H-N
                        validIdx = find(loadedColoumb(i:numOfNodes, j, k) > 2.1) + (i - 1);
                        computedColoumb(validIdx, j, k) = iComputeColoumb(1, 7, 1.01);
                        computedColoumb(j, validIdx, k) = computedColoumb(validIdx, j, k);
                        i = numOfNodes + 1;

                    elseif Zi == 6 % C-N
                        avgLen = (1.47 + 1.27 + 1.15) / 3;
                        computedColoumb(i, j, k) = iComputeColoumb(6, 7, avgLen);
                        computedColoumb(j, i, k) = computedColoumb(i, j, k);
                        i = i + 1;

                    elseif Zi == 8 % O-N (same as N-O avg)
                        avgLen = (1.44 + 1.20 + 1.06) / 3;
                        computedColoumb(i, j, k) = iComputeColoumb(8, 7, avgLen);
                        computedColoumb(j, i, k) = computedColoumb(i, j, k);
                        i = i + 1;

                    elseif Zi == 9 % F-N (N-F)
                        computedColoumb(i, j, k) = iComputeColoumb(9, 7, 1.39);
                        computedColoumb(j, i, k) = computedColoumb(i, j, k);
                        i = i + 1;

                    else % N-N
                        avgLen = (1.46 + 1.22 + 1.10) / 3;
                        computedColoumb(i, j, k) = iComputeColoumb(7, 7, avgLen);
                        computedColoumb(j, i, k) = computedColoumb(i, j, k);
                        i = i + 1;
                    end

                % --- C (6) ---
                elseif Zj == 6 % Carbon
                    if Zi == 1 % H-C
                        validIdx = find(loadedColoumb(i:numOfNodes, j, k) > 2.1) + (i - 1);
                        computedColoumb(validIdx, j, k) = iComputeColoumb(1, 6, 1.09);
                        computedColoumb(j, validIdx, k) = computedColoumb(validIdx, j, k);
                        i = numOfNodes + 1;

                    elseif Zi == 7 % N-C (same as C-N avg)
                        avgLen = (1.47 + 1.27 + 1.15) / 3;
                        computedColoumb(i, j, k) = iComputeColoumb(7, 6, avgLen);
                        computedColoumb(j, i, k) = computedColoumb(i, j, k);
                        i = i + 1;

                    elseif Zi == 8 % O-C (same as C-O avg)
                        avgLen = (1.43 + 1.23 + 1.13) / 3;
                        computedColoumb(i, j, k) = iComputeColoumb(8, 6, avgLen);
                        computedColoumb(j, i, k) = computedColoumb(i, j, k);
                        i = i + 1;

                    elseif Zi == 9 % F-C (C-F)
                        computedColoumb(i, j, k) = iComputeColoumb(9, 6, 1.35);
                        computedColoumb(j, i, k) = computedColoumb(i, j, k);
                        i = i + 1;

                    else % C-C
                        avgLen = (1.54 + 1.34 + 1.21) / 3;
                        computedColoumb(i, j, k) = iComputeColoumb(6, 6, avgLen);
                        computedColoumb(j, i, k) = computedColoumb(i, j, k);
                        i = i + 1;
                    end

                % --- F (9) ---
                elseif Zj == 9 
                    if Zi == 1 
                        validIdx = find(loadedColoumb(i:numOfNodes, j, k) > 2.1) + (i - 1);
                        computedColoumb(validIdx, j, k) = iComputeColoumb(1, 9, 0.92);
                        computedColoumb(j, validIdx, k) = computedColoumb(validIdx, j, k);
                        i = numOfNodes + 1;

                    elseif Zi == 6 
                        computedColoumb(i, j, k) = iComputeColoumb(6, 9, 1.35);
                        computedColoumb(j, i, k) = computedColoumb(i, j, k);
                        i = i + 1;

                    elseif Zi == 7 
                        computedColoumb(i, j, k) = iComputeColoumb(7, 9, 1.39);
                        computedColoumb(j, i, k) = computedColoumb(i, j, k);
                        i = i + 1;

                    elseif Zi == 8 
                        computedColoumb(i, j, k) = iComputeColoumb(8, 9, 1.42);
                        computedColoumb(j, i, k) = computedColoumb(i, j, k);
                        i = i + 1;

                    else 
                        computedColoumb(i, j, k) = iComputeColoumb(9, 9, 1.42);
                        computedColoumb(j, i, k) = computedColoumb(i, j, k);
                        i = i + 1;
                    end

                else
                    % If you ever get other elements, just skip
                    i = i + 1;
                end

            else
                i = i + 1;
            end
        end

        j = j + 1;
        Zj = Z(j);
    end
end

%% Compute binary adjacency array
absDiff = abs(computedColoumb - loadedColoumb);
isConnected = (computedColoumb > 0) & (absDiff < tolerance);
adjacency(isConnected) = 1;

% (optional) clear diagonal
for k = 1:numofMolecules
    adjacency(:,:,k) = adjacency(:,:,k) - diag(diag(adjacency(:,:,k)));
end
end

%% helper
function C = iComputeColoumb(atomicNum1, atomicNum2, bondLength)
atomicLength = 1.88973; % angstrom -> bohr
C = (atomicNum1 * atomicNum2) / (bondLength * atomicLength);
end
