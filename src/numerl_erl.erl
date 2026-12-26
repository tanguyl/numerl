-module(numerl_erl).
-include("numerl.hrl").

-export([
    rnd_matrix/1,
    matrix/1,
    get/3,
    at/2,
    mtfli/1,
    mtfl/1,
    row/2,
    col/2,
    equals/2,
    element_wise/3,
    add/2,
    sub/2,
    divide/2,
    mult/2,
    transpose/1,
    eye/1,
    zeros/2,
    inv/1,
    inv/3,
    nrm2/1,
    vec_dot/2,
    dot/2,
    mult_transposed/2,
    binary_sum_product/2
]).

%Creates a random matrix.
rnd_matrix(N) ->
    L = [[rand:uniform() || _ <- lists:seq(1, N)] || _ <- lists:seq(1, N)],
    matrix(L).

matrix([]) ->
    #matrix{n_rows = 0, n_cols = 0, bin = <<>>};
matrix([FirstRow | _] = Rows) ->
    N = length(FirstRow),
    M = length(Rows),

    case
        lists:all(fun(Row) -> length(Row) =:= N end, Rows)
    of
        true ->
            Binary = << <<(float(Elem)):64/float-native>> || Row <- Rows, Elem <- Row >>,
            #matrix{n_rows = M, n_cols = N, bin = Binary};
        false ->
            erlang:error(badarg)
    end.

-doc """
From matrix M, retreive the element at J'th column of the I'th row; 1-based.
""".
-spec get(pos_integer(), pos_integer(), m()) -> float().
get(I, J, #matrix{n_cols = NCols} = Matrix) ->
    at(Matrix, (I - 1) * NCols + J).

-doc """
From matrix Matrix, retreive the N'th element of its binary.
Legacy: at(#matrix, number) is supported; thought at(number, #matrix) will be the future way to handle it.
""".
-spec at(m(), pos_integer()) -> float().
at(N, #matrix{} = M) when is_integer(N) ->
    at(M, N);
at(#matrix{bin = Binary}, N) when is_integer(N),
                                   N > 0,
                                   N =< byte_size(Binary) div 8 ->
    <<_:((N - 1) * 8)/binary, Value:64/float-native, _/binary>> = Binary,
    Value;
at(_, _) ->
    erlang:error(badarg).

-doc """
Matrix To Int List (mtil, mtfli): convert a matrix to a flattened list of integers.
""".
-spec mtfli(m()) -> [integer()].
mtfli(#matrix{bin = Binary}) ->
    [floor(Value) || <<Value:64/float-native>> <= Binary].

-doc """
Matrix To Float List (mtfl): convert a matrix to a flattened list of doubles.
""".
-spec mtfl(m()) -> [float()].
mtfl(#matrix{bin = Binary}) ->
    [Value || <<Value:64/float-native>> <= Binary].

-doc """
Returns as a matrix, the N'th row (1-based) of a matrix.
""".
-spec row(pos_integer(), m()) -> m().
row(N, #matrix{n_cols = NCols, n_rows = NRows, bin = Binary}) when N > 0, N =< NRows ->
    RowBytes = NCols * 8,
    RowBinary = binary:part(Binary, (N - 1) * RowBytes, RowBytes),
    #matrix{n_cols = NCols, n_rows = 1, bin = RowBinary};
row(_, _) ->
    erlang:error(badarg).

-doc """
Returns as a matrix, the N'th column (1-based) of a matrix.
""".
-spec col(pos_integer(), m()) -> m().
col(N, #matrix{n_cols = NCols, n_rows = NRows, bin = Binary}) when N > 0, N =< NCols ->
    ColOffset = (NCols - 1) * 8,
    RowBytes = NRows * 8,
    ColBinary = << <<(binary:part(Binary, RowIdx * RowBytes + ColOffset, 8))/binary>> || RowIdx <- lists:seq(0, NRows - 1) >>,
    #matrix{n_cols = 1, n_rows = NRows, bin = ColBinary};
col(_, _) ->
    erlang:error(badarg).

-doc """
Check if two matrices have the same content.
""".
-spec equals(m(), m()) -> boolean().
equals(#matrix{n_cols = NC1, n_rows = NR1} = M1, #matrix{n_cols = NC2, n_rows = NR2} = M2)
when NC1 =:= NC2, NR1 =:= NR2 ->
    lists:all(
        fun(E) -> float_eq(E) end,
        lists:zip(mtfl(M1), mtfl(M2))
    );
equals(_, _) ->
    false.

float_eq({A, B}) ->
    float_eq(A, B, 1.0e-15).
float_eq(A, B, AbsTol) ->
    Diff = abs(A - B),
    Diff =< AbsTol.

-doc """
Perform the provided function (of float input) element-wise on L,R inputs of matrices / number.
At least one of L or R needs to be a matrix.
""".
-spec element_wise
    (fun((float(), float()) -> float()), m(), m()) -> m();
    (fun((float(), float()) -> float()), float(), m()) -> m();
    (fun((float(), float()) -> float()), m(), float()) -> m().
element_wise(F, Number, #matrix{bin = Binary} = Matrix) when is_function(F, 2), is_number(Number) ->
    ResultBinary = << <<(F(float(Number), Extracted)):64/native-float>> || <<Extracted:64/native-float>> <= Binary >>,
    Matrix#matrix{bin = ResultBinary};
element_wise(F, #matrix{bin = Binary} = Matrix, Number) when is_function(F, 2), is_number(Number) ->
    ResultBinary = << <<(F(Extracted, float(Number))):64/native-float>> || <<Extracted:64/native-float>> <= Binary >>,
    Matrix#matrix{bin = ResultBinary};
element_wise(
    F,
    #matrix{n_cols = LNCols, n_rows = LNRows} = LMatrix,
    #matrix{n_cols = RNCols, n_rows = RNRows} = RMatrix
) when
    LNCols =:= RNCols,
    LNRows =:= RNRows
->
    ResultBinary = <<
        <<(F(at(Offset, LMatrix), at(Offset, RMatrix))):64/native-float>>
        || Offset <- lists:seq(1, LNCols * RNRows)
    >>,
    LMatrix#matrix{bin = ResultBinary}.

-doc """
Perform element-wise addition of two matrices, or a number with a matrix.
""".
-spec add
    (m(), m()) -> m();
    (number(), m()) -> m();
    (m(), number()) -> m().
add(L, R) ->
    element_wise(fun(A, B) -> A + B end, L, R).

-doc """
Perform element-wise substraction of two matrices, or a number with a matrix.
""".
-spec sub
    (m(), m()) -> m();
    (number(), m()) -> m();
    (m(), number()) -> m().
sub(L, R) ->
    element_wise(fun(A, B) -> A - B end, L, R).

-doc """
Perform element-wise division of two matrices, or a number with a matrix.
""".
-spec divide
    (m(), m()) -> m();
    (number(), m()) -> m();
    (m(), number()) -> m().
divide(L, R) ->
    element_wise(fun(A, B) -> A / B end, L, R).

-doc """
Perform elment-wise multiplication of two matrices, or a number with a matrix.
""".
-spec mult
    (m(), m()) -> m();
    (number(), m()) -> m();
    (m(), number()) -> m().
mult(L, R) ->
    element_wise(fun(A, B) -> A * B end, L, R).

-doc """
Transposes input matrix.
""".
-spec transpose(m()) -> m().
transpose(#matrix{n_cols = NCols, n_rows = NRows} = Matrix) ->
    TransposedBinary = << <<(get(Row, Col, Matrix)):64/native-float>> || Col <- lists:seq(1, NCols), Row <- lists:seq(1, NRows) >>,
    Matrix#matrix{n_cols = NRows, n_rows = NCols, bin = TransposedBinary}.

-doc"""
Returns a square NxN matrix, containing the value 1 on its diagonal and 0 everywhere else.
""".
-spec eye(pos_integer()) -> m().
eye(N) when N > 0 ->
    #matrix{n_cols = N, n_rows = N,
        bin = <<
            <<(if I == J -> 1; true -> 0 end):64/native-float>>
            || I <- lists:seq(1, N), J <- lists:seq(1, N)
        >>
    }.

-doc"""
Returns a NxM matrix, containing the value 0.
""".
-spec zeros(pos_integer(), pos_integer()) -> m().
zeros(N, M) when N > 0, M > 0 ->
    #matrix{n_cols = N, n_rows = M,
        bin = << <<0:64/native-float>> || _ <- lists:seq(1, N), _ <- lists:seq(1, M) >>
    }.

inv(#matrix{n_cols = 1, n_rows = 1,
    bin = <<A:64/native-float>>
}) ->
    if
        A =:= 0 -> erlang:error(badarith);
        true    -> #matrix{n_cols = 1, n_rows = 1, bin = <<(1 / A):64/native-float>>}
    end;
inv(#matrix{n_cols = 2, n_rows = 2,
    bin = <<
        A:64/native-float,
        B:64/native-float,
        C:64/native-float,
        D:64/native-float
    >>
}) ->
    Det = A * D - B * C,
    if
        Det =:= 0 -> erlang:error(badarith);
        true ->
            #matrix{
                n_cols = 2, n_rows = 2,
                bin = << (D / Det):64/native-float, (-B / Det):64/native-float, (-C / Det):64/native-float, (A / Det):64/native-float >>
            }
    end;
inv(#matrix{n_cols = 3, n_rows = 3,
    bin = <<
        A:64/native-float, B:64/native-float, C:64/native-float,
        D:64/native-float, E:64/native-float, F:64/native-float,
        G:64/native-float, H:64/native-float, I:64/native-float
    >>
}) ->
    % Generated via AI.
    C11 = E * I - F * H,
    C12 = -(D * I - F * G),
    C13 = D * H - E * G,

    C21 = -(B * I - C * H),
    C22 = A * I - C * G,
    C23 = -(A * H - B * G),

    C31 = B * F - C * E,
    C32 = -(A * F - C * D),
    C33 = A * E - B * D,

    Det = A * C11 + B * C12 + C * C13,
    if
        Det =:= 0 -> erlang:error(badarith);
        true ->
            %% Adjugate is the transpose of the cofactor matrix, stored row-major.
            #matrix{
                n_cols = 3, n_rows = 3,
                bin = <<
                    (C11 / Det):64/native-float, (C21 / Det):64/native-float, (C31 / Det):64/native-float,
                    (C12 / Det):64/native-float, (C22 / Det):64/native-float, (C32 / Det):64/native-float,
                    (C13 / Det):64/native-float, (C23 / Det):64/native-float, (C33 / Det):64/native-float
                >>
            }
    end;
inv(#matrix{n_cols = 4, n_rows = 4,
    bin = <<
        A00:64/native-float, A01:64/native-float, A02:64/native-float, A03:64/native-float,
        A10:64/native-float, A11:64/native-float, A12:64/native-float, A13:64/native-float,
        A20:64/native-float, A21:64/native-float, A22:64/native-float, A23:64/native-float,
        A30:64/native-float, A31:64/native-float, A32:64/native-float, A33:64/native-float
    >>
}) ->
    %% 2x2 sub-determinants of the top two rows
    S0 = A00 * A11 - A10 * A01,
    S1 = A00 * A12 - A10 * A02,
    S2 = A00 * A13 - A10 * A03,
    S3 = A01 * A12 - A11 * A02,
    S4 = A01 * A13 - A11 * A03,
    S5 = A02 * A13 - A12 * A03,

    %% 2x2 sub-determinants of the bottom two rows
    C5 = A22 * A33 - A32 * A23,
    C4 = A21 * A33 - A31 * A23,
    C3 = A21 * A32 - A31 * A22,
    C2 = A20 * A33 - A30 * A23,
    C1 = A20 * A32 - A30 * A22,
    C0 = A20 * A31 - A30 * A21,

    Det = S0 * C5 - S1 * C4 + S2 * C3 + S3 * C2 - S4 * C1 + S5 * C0,
    if
        Det == 0.0 -> erlang:error(badarith);
        true ->
            InvDet = 1.0 / Det,
            #matrix{
                n_cols = 4, n_rows = 4,
                bin = <<
                    (( A11 * C5 - A12 * C4 + A13 * C3) * InvDet):64/native-float,
                    ((-A01 * C5 + A02 * C4 - A03 * C3) * InvDet):64/native-float,
                    (( A31 * S5 - A32 * S4 + A33 * S3) * InvDet):64/native-float,
                    ((-A21 * S5 + A22 * S4 - A23 * S3) * InvDet):64/native-float,

                    ((-A10 * C5 + A12 * C2 - A13 * C1) * InvDet):64/native-float,
                    (( A00 * C5 - A02 * C2 + A03 * C1) * InvDet):64/native-float,
                    ((-A30 * S5 + A32 * S2 - A33 * S1) * InvDet):64/native-float,
                    (( A20 * S5 - A22 * S2 + A23 * S1) * InvDet):64/native-float,

                    (( A10 * C4 - A11 * C2 + A13 * C0) * InvDet):64/native-float,
                    ((-A00 * C4 + A01 * C2 - A03 * C0) * InvDet):64/native-float,
                    (( A30 * S4 - A31 * S2 + A33 * S0) * InvDet):64/native-float,
                    ((-A20 * S4 + A21 * S2 - A23 * S0) * InvDet):64/native-float,

                    ((-A10 * C3 + A11 * C1 - A12 * C0) * InvDet):64/native-float,
                    (( A00 * C3 - A01 * C1 + A02 * C0) * InvDet):64/native-float,
                    ((-A30 * S3 + A31 * S1 - A32 * S0) * InvDet):64/native-float,
                    (( A20 * S3 - A21 * S1 + A22 * S0) * InvDet):64/native-float
                >>
            }
    end;
inv(#matrix{n_cols = N, n_rows = N, bin = ABinary}) ->
    % Use Gauss Jordan: create matrix B = [A | I], operate to obtain [I | A-1].
    B = [
        #matrix{
            n_cols = N * 2,
            n_rows = 1,
            bin = binary:join(
                [
                    binary:part(ABinary, (I - 1) * N * 8, N * 8),
                    << <<(if I =:= J -> 1; true -> 0 end):64/native-float>> || J <- lists:seq(1, N) >>
                ],
                <<>>
            )
        }
        || I <- lists:seq(1, N)
    ],

    inv(1, N, B).

-doc """
inv(K,N, ListOfMatrices)
ListOfMatrices is a representation of B = [A | I] being inverted, at the K iteration out of N.
ListOfMatrices is a list of matrix rows, for cleaner work.
""".
inv(K, N, ListOfMatrices) when K =:= N + 1 ->
    % Extract the "right side" of B = [I | A-1].
    #matrix{
        n_cols = N,
        n_rows = N,
        bin = binary:join(
            lists:map(
                fun(#matrix{bin = Binary}) -> binary:part(Binary, 8 * N, 8 * N) end,
                ListOfMatrices
            ),
            <<>>
        )
    };
inv(K, N, ListOfMatrices) ->
    % Find the pivot - highest value in the diagonal of the remaining rows.
    {PivotIndex, PivotValue} = lists:foldl(
        fun({Index, Matrix}, {_, OldPivot} = OldRow) ->
            if Index < K -> OldRow;
            true ->
                NewPivot = at(K, Matrix),
                if abs(NewPivot) > abs(OldPivot) -> {Index, NewPivot};
                true                             -> OldRow
                end
            end
        end,
        {0, 0},
        lists:enumerate(ListOfMatrices)
    ),

    PivotRowNormalized = divide(lists:nth(PivotIndex, ListOfMatrices), PivotValue),

    Reduce = fun(ReducedRow) -> sub(ReducedRow, mult(PivotRowNormalized, at(K, ReducedRow))) end,

    if PivotValue =:= +0.0 -> erlang:error(badarg);
    true ->
        % Swap to position K the pivot row.
        % Reduce rows.
        ReorderedReducedListOfMatrices = [
            if
                Index == K          -> PivotRowNormalized;
                Index == PivotIndex -> Reduce(lists:nth(K, ListOfMatrices));
                true                -> Reduce(Row)
            end
            || {Index, Row} <- lists:enumerate(ListOfMatrices)
        ],
        inv(K + 1, N, ReorderedReducedListOfMatrices)
    end.

-doc"""
Returns the square root of the squared elements's sum from input vector (matrices of single column or/and single row).
""".
-spec nrm2(m()) -> float().
nrm2(#matrix{n_cols = NCols, n_rows = NRows, bin = Bin})
when min(NCols, NRows) =:= 1 ->
    math:sqrt(binary_sum_product(Bin, Bin)).

-doc"""
Returns the dot product of vectors L and R (matrices of single column or/and single row).
""".
-spec vec_dot(m(), m()) -> float().
vec_dot(
    #matrix{n_cols = LNCols, n_rows = LNRows, bin = LBin},
    #matrix{n_cols = RNCols, n_rows = RNRows, bin = RBin}
) when
    max(LNCols, LNRows) =:= max(RNCols, RNRows),
    min(LNCols, LNRows) =:= 1,
    min(RNCols, RNRows) =:= 1
->
    binary_sum_product(LBin, RBin).

-doc """
Perform the dot product / multiplication of two matrices.
""".
-spec dot(m(), m()) -> m().
dot(#matrix{n_cols = ITSize} = L, #matrix{n_rows = ITSize} = R) ->
    mult_transposed(L, transpose(R)).

-doc """
Multiply input matrices L and R, considering R to be transposed.
""".
-spec mult_transposed(m(), m()) -> m().
mult_transposed(
    #matrix{n_cols = LNCols, n_rows = LNRows, bin = LBin},
    #matrix{n_cols = RNCols, n_rows = RNRows, bin = RBin}
) when LNCols =:= RNCols ->
    IterationSize = LNCols * 8,
    MultBinary = <<
        <<(
            binary_sum_product(
                binary:part(LBin, (LeftShift - 1) * IterationSize, IterationSize),
                binary:part(RBin, (RightShift - 1) * IterationSize, IterationSize)
            )
        ):64/native-float>>
        || LeftShift <- lists:seq(1, LNRows), RightShift <- lists:seq(1, RNRows)
    >>,
    #matrix{n_rows = LNRows, n_cols = RNRows, bin = MultBinary}.

-doc """
Performs the sum of products, element wise, taking elements from input binaries.
""".
-spec binary_sum_product(binary(), binary()) -> float().
binary_sum_product(LBinary, RBinary) -> binary_sum_product(LBinary, RBinary, 0.0).
binary_sum_product(<<>>, <<>>, Acc) -> Acc;
binary_sum_product(<<L:64/native-float, LRest/binary>>, <<R:64/native-float, RRest/binary>>, Acc) ->
    binary_sum_product(LRest, RRest, Acc + (L * R)).
