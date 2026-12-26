-module(numerl).
-on_load(init/0).
-export([
    enable_nif/0, disable_nif/0, is_nif_enabled/0, is_nif_loaded/0,
    inv_erl/1, get_nif/3, at_nif/2, mtfli_nif/1, mtfl_nif/1, row_nif/2, col_nif/2, add_nif/2, sub_nif/2, divide_nif/2, mult_nif/2, transpose_nif/1, eye_nif/1, zeros_nif/2, equals_nif/2,

    eval/1, eye/1, zeros/2, equals/2, element_wise/3, add/2, sub/2,mult/2, divide/2, matrix/1, rnd_matrix/1, get/3, at/2, mtfli/1, mtil/1, mtfl/1, row/2, col/2, transpose/1, inv/1, nrm2/1, vec_dot/2, dot/2
]).


-record(matrix, {
    n_rows :: non_neg_integer(),
    n_cols :: non_neg_integer(),
    bin    :: binary()
}).

-type m() :: #matrix{}.
-export_type([m/0]).


-define(NIF_ENABLED, {?MODULE, nif_enabled}).
-define(NIF_LOADED, {?MODULE, nif_loaded}).

-spec init() -> ok | {error, term()}.
init() ->
    Dir = case code:priv_dir(numerl) of
        {error, bad_name} ->
            filename:join(
                filename:dirname(
                    filename:dirname(code:which(?MODULE))),
                "priv"
            );
        D ->
            D
    end,
    SoName = filename:join(Dir, "numerl"),
    case erlang:load_nif(SoName, 0) of
        ok ->
            persistent_term:put(?NIF_ENABLED, true),
            persistent_term:put(?NIF_LOADED, true),
            ok;
        {error, {reload, _}} ->
            %% Already loaded during code reload
            ok;
        {error, _} = Err ->
            persistent_term:put(?NIF_ENABLED, false),
            persistent_term:put(?NIF_LOADED, false),

            Err
    end.

-spec enable_nif() -> ok | {error, nif_not_loaded}.
enable_nif() ->
    case is_nif_loaded() of
        true  -> persistent_term:put(?NIF_ENABLED, true), ok;
        false -> {error, nif_not_loaded}
    end.

-spec disable_nif() -> ok.
disable_nif() ->
    persistent_term:put(?NIF_ENABLED, false),
    ok.

-spec is_nif_enabled() -> boolean().
is_nif_enabled() ->
    try persistent_term:get(?NIF_ENABLED) of
        true -> true;
        _    -> false
    catch
        error:badarg -> false
    end.

is_nif_loaded() ->
    persistent_term:get(?NIF_LOADED).

%Creates a random matrix.
rnd_matrix(N)->
    L = [[rand:uniform() || _ <- lists:seq(1,N) ] || _ <- lists:seq(1,N)],
    matrix(L).

%Combine multiple functions.
eval([L,O,R|T])->
    F = fun numerl:O/2,
    eval([F(L,R) |T]);
eval([Res])->
    Res.


-doc """
Creates an `n_rows` by `n_rows` row-major matrix from a list of equal-length number rows.
Raises `badarg` if rows have unequal lengths or contain non-numeric values.
""".
-spec matrix([[number()]]) -> m().

matrix(List) ->
    case is_nif_enabled() of
        true  -> matrix_nif(List);
        _     -> matrix_erl(List)
    end.

matrix_nif (_) -> nif_not_loaded.
matrix_erl([]) ->
    #matrix{n_rows = 0, n_cols = 0, bin = <<>>};
matrix_erl([FirstRow | _] = Rows) ->
    N = length(FirstRow),
    M = length(Rows),

    case
        lists:all( fun(Row)-> length(Row) =:= N end, Rows)
    of
        true ->
            Binary = << <<(float(Elem)):64/float-native>> || Row <- Rows, Elem <- Row >>,
            #matrix{n_rows = M,n_cols = N, bin = Binary};
        false ->
            erlang:error(badarg)
    end.



-doc """
From matrix M, retreive the element at J'th column of the I'th row; 1-based.
""".
-spec get(pos_integer(), pos_integer(), m()) -> float().
get(I, J, #matrix{n_cols = NCols}=Matrix) ->
    at(Matrix, (I-1)*NCols + J).

get_nif(_,_,_) -> nif_not_loaded.


-doc """
From matrix Matrix, retreive the N'th element of its binary.
Legacy: at(#matrix, number) is supported; thought at(number, #matrix) will be the future way to handle it.
""".
-spec at(m(), pos_integer()) -> float().
at(N, #matrix{}=M) when is_integer(N) ->
    at(M,N);
at(#matrix{bin = Binary}, N) when   is_integer(N),
                                    N > 0,
                                    N =< byte_size(Binary) div 8 ->
    <<_:((N-1)*8)/binary, Value:64/float-native, _/binary>> = Binary,
    Value;
at(_,_)->
    erlang:error(badarg).

at_nif(_,_) -> nif_not_loaded.


-doc """
Matrix To Int List (mtil, mtfli): convert a matrix to a flattened list of integers.
""".
-spec mtfli(m()) -> [integer()].
mtfli(#matrix{}=Matrix)->mtil(Matrix).

-spec mtil(m()) -> [integer()].
mtil(#matrix{bin = Binary})->
    [floor(Value) || <<Value : 64/float-native>> <= Binary].

mtfli_nif(_) -> nif_not_loaded.


-doc """
Matrix To Float List (mtfl): convert a matrix to a flattened list of doubles.
""".
-spec mtfl(m()) -> [float()].
mtfl(#matrix{bin = Binary})->
    [Value || <<Value : 64/float-native>> <= Binary].

mtfl_nif(_) -> nif_not_loaded.


-doc """
Returns as a matrix, the N'th row (1-based) of a matrix.
""".
-spec row(pos_integer(), m()) -> m().
row(N, #matrix{n_cols = NCols, n_rows = NRows, bin = Binary}) when N > 0, N =< NRows ->
    RowBytes = NCols*8,
    RowBinary = binary:part(Binary, (N-1)*RowBytes, RowBytes),
    #matrix{n_cols = NCols, n_rows = 1,  bin = RowBinary};
row(_,_)->
    erlang:error(badarg).

row_nif(_,_) -> nif_not_loaded.


-doc """
Returns as a matrix, the N'th column (1-based) of a matrix.
""".
-spec col(pos_integer(), m()) -> m().
col(N,#matrix{n_cols = NCols, n_rows = NRows, bin = Binary}) when N > 0, N =< NCols ->
    ColOffset = (NCols - 1) * 8,
    RowBytes = NRows * 8,
    ColBinary =   << <<(binary:part(Binary, RowIdx * RowBytes + ColOffset, 8))/binary>>|| RowIdx <- lists:seq(0, NRows - 1) >>,
    #matrix{n_cols = 1, n_rows = NRows, bin = ColBinary};
col(_,_)->
    erlang:error(badarg).

col_nif(_,_) -> nif_not_loaded.


-doc """
Check if two matrices have the same content.
""".
-spec equals(m(), m())-> boolean().
equals(#matrix{n_cols = NC1, n_rows = NR1} = M1, #matrix{n_cols = NC2, n_rows = NR2} = M2)
when NC1 =:= NC2, NR1 =:= NR2 ->
    lists:all(
        fun (E) -> float_eq(E) end,
        lists:zip(mtfl(M1), mtfl(M2))
    );
equals(_,_)->
    false.
equals_nif(_,_) -> nif_not_loaded.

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

element_wise(F, Number, #matrix{bin = Binary} = Matrix ) when is_function(F,2), is_number(Number) ->
    ResultBinary = << <<(F(float(Number), Extracted)):64/native-float>> || <<Extracted:64/native-float>> <= Binary >>,
    Matrix#matrix{bin = ResultBinary};
element_wise(F, #matrix{bin = Binary} = Matrix, Number) when is_function(F,2), is_number(Number) ->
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
        ||  Offset <- lists:seq(1, LNCols * RNRows)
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
    element_wise( fun(A,B) -> A + B end, L , R).
add_nif(_,_) -> nif_not_loaded.

-doc """
Perform element-wise substraction of two matrices, or a number with a matrix.
""".
-spec sub
    (m(), m()) -> m();
    (number(), m()) -> m();
    (m(), number()) -> m().
sub(L, R) ->
    element_wise( fun(A,B) -> A - B end, L , R).
sub_nif(_,_) -> nif_not_loaded.


-doc """
Perform element-wise division of two matrices, or a number with a matrix.
""".
-spec divide
    (m(), m()) -> m();
    (number(), m()) -> m();
    (m(), number()) -> m().
divide(L, R) ->
    element_wise( fun(A,B) -> A / B end, L , R).
divide_nif(_,_) -> nif_not_loaded.


-doc """
Perform elment-wise multiplication of two matrices, or a number with a matrix.
""".
-spec mult
    (m(), m()) -> m();
    (number(), m()) -> m();
    (m(), number()) -> m().
mult(L, R) ->
    element_wise( fun(A,B) -> A * B end, L , R).
mult_nif(_,_) -> nif_not_loaded.


-doc """
Transposes input matrix.
""".
-spec transpose(m()) -> m().
transpose(#matrix{n_cols = NCols, n_rows = NRows} = Matrix)->
    TransposedBinary = << <<(get(Row, Col, Matrix)):64/native-float >> || Col <-lists:seq(1, NCols), Row <-lists:seq(1, NRows) >>,
    Matrix#matrix{n_cols = NRows, n_rows = NCols, bin=TransposedBinary}.

transpose_nif(_) -> nif_not_loaded.


-doc"""
Returns a square NxN matrix, containing the value 1 on its diagonal and 0 everywhere else.
""".
-spec eye(pos_integer()) -> m().
eye(N) when N > 0 ->
    #matrix{n_cols = N, n_rows = N,
        bin = <<
            <<( if I==J -> 1;  true -> 0 end):64/native-float>>
            || I <- lists:seq(1, N), J <- lists:seq(1,N)
        >>
    }.
eye_nif(_) -> nif_not_loaded.


-doc"""
Returns a NxM matrix, containing the value 0.
""".
-spec zeros(pos_integer(), pos_integer()) -> m().
zeros(N, M) when N > 0, M > 0 ->
    #matrix{n_cols = N, n_rows = M,
        bin = << <<0:64/native-float>> || _ <- lists:seq(1, N), _ <- lists:seq(1,M) >>
    }.
zeros_nif(_,_) -> nif_not_loaded.

-doc"""
Returns the inverse of input square matrix.
""".
-spec inv(m()) -> m().
inv(Matrix) ->
    case is_nif_enabled() of
        true  -> inv_nif(Matrix);
        _     -> inv_erl(Matrix)
    end.

inv_nif(_) -> nif_not_loaded.

inv_erl(#matrix{n_cols = 1, n_rows = 1,
    bin = <<A:64/native-float>>
})->
    if
        A =:= 0 -> erlang:error(badarith);
        true    -> #matrix{n_cols = 1, n_rows = 1, bin = <<(1/A): 64/native-float>>}
    end;
inv_erl(#matrix{n_cols = 2, n_rows = 2,
    bin = <<
        A:64/native-float,
        B:64/native-float,
        C:64/native-float,
        D:64/native-float
    >>
})->
    Det = A*D - B*C,
    if
        Det =:= 0 -> erlang:error(badarith);
        true ->
            #matrix{
                n_cols = 2, n_rows = 2,
                bin = << (D/Det):64/native-float, (-B/Det):64/native-float, (-C/Det):64/native-float, (A/Det):64/native-float >>
            }
    end;
inv_erl(#matrix{n_cols = N, n_rows = N, bin = ABinary})->
    % Use Gauss Jordan: create matrix B = [A | I], operate to obtain [I | A-1].
    B = [
        #matrix{
            n_cols = N*2,
            n_rows = 1,
            bin = binary:join(
                [
                    binary:part(ABinary, (I-1) * N * 8, N * 8),
                    << <<(if I =:= J -> 1; true -> 0 end):64/native-float>> || J <- lists:seq(1,N)>>
                ],
                <<>>
            )
        }
        || I <- lists:seq(1,N)
    ],

    inv_erl(1, N, B).

-doc """
inv(K,N, ListOfMatrices)
ListOfMatrices is a representation of B = [A | I] being inverted, at the K iteration out of N.
ListOfMatrices is a list of matrix rows, for cleaner work.
""".
inv_erl(K, N, ListOfMatrices) when K =:= N+1->
    % Extract the "right side" of B = [I | A-1].
    #matrix{
        n_cols = N,
        n_rows = N,
        bin = binary:join(
            lists:map(
                fun (#matrix{bin = Binary})-> binary:part(Binary, 8*N, 8*N) end,
                ListOfMatrices
            ),
            <<>>
        )
    };
inv_erl(K, N, ListOfMatrices)->
    % Find the pivot - highest value in the diagonal of the remaining rows.
    {PivotIndex, PivotValue} = lists:foldl(
        fun ({Index, Matrix}, {_, OldPivot} = OldRow) ->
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

    Reduce = fun (ReducedRow) -> sub(ReducedRow, mult(PivotRowNormalized, at(K, ReducedRow))) end,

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
        inv_erl(K+1, N, ReorderedReducedListOfMatrices)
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
dot(#matrix{n_cols = ITSize} = L, #matrix{n_rows = ITSize} = R)->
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
-spec binary_sum_product (binary(), binary()) -> float().
binary_sum_product(LBinary, RBinary) -> binary_sum_product(LBinary, RBinary, 0.0).
binary_sum_product(<<>>, <<>>, Acc) -> Acc;
binary_sum_product(<<L:64/native-float, LRest/binary>>, <<R:64/native-float, RRest/binary>>, Acc) ->
    binary_sum_product(LRest, RRest, Acc + (L*R)).
