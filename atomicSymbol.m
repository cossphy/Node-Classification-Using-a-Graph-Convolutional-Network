function [symbol, count] = atomicSymbol(atomicNum)
% ATOMICSYMBOL Convert atomic number to symbol
%   Supports QM9 elements: H, C, N, O, F, S
%   Ignores padding atoms (atomicNum == 0)

% remove padding (QM9 uses 0)
atomicNum = atomicNum(atomicNum > 0);

numSymbols = numel(atomicNum);
symbol = strings(numSymbols, 1);
count  = strings(numSymbols, 1);

hCount = 0;
cCount = 0;
nCount = 0;
oCount = 0;
fCount = 0;
sCount = 0;

for i = 1:numSymbols
    switch atomicNum(i)
        case 1
            hCount = hCount + 1;
            symbol(i) = "H";
            count(i)  = "H" + hCount;

        case 6
            cCount = cCount + 1;
            symbol(i) = "C";
            count(i)  = "C" + cCount;

        case 7
            nCount = nCount + 1;
            symbol(i) = "N";
            count(i)  = "N" + nCount;

        case 8
            oCount = oCount + 1;
            symbol(i) = "O";
            count(i)  = "O" + oCount;

        case 9
            fCount = fCount + 1;
            symbol(i) = "F";
            count(i)  = "F" + fCount;

        case 16
            sCount = sCount + 1;
            symbol(i) = "S";
            count(i)  = "S" + sCount;
    end
end

end
