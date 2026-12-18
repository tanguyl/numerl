-module(numerl).
-on_load(init/0).
-export([ eval/1, eye/1, zeros/2, equals/2, element_wise/3, add/2, sub/2,mult/2, divide/2, matrix/1, rnd_matrix/1, get/3, at/2, mtfli/1, mtil/1, mtfl/1, row/2, col/2, transpose/1, inv/1, nrm2/1, vec_dot/2, dot/2]).


-record(matrix, {
    n_rows :: non_neg_integer(),
    n_cols :: non_neg_integer(),
    bin    :: binary()
}).

-opaque m() :: #matrix{}.
-export_type([m/0]).


init()->
    ok.

%Creates a random matrix.
rnd_matrix(N)->
    L = [[rand:uniform(20) || _ <- lists:seq(1,N) ] || _ <- lists:seq(1,N)],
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

matrix([]) ->
    #matrix{n_rows = 0, n_cols = 0, bin = <<>>};
matrix([FirstRow | _] = Rows) ->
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


-doc """
Matrix To Int List (mtil, mtfli): convert a matrix to a flattened list of integers.
""".
-spec mtfli(m()) -> [integer()].
mtfli(#matrix{}=Matrix)->mtil(Matrix).

-spec mtil(m()) -> [integer()].
mtil(#matrix{bin = Binary})->
    [floor(Value) || <<Value : 64/float-native>> <= Binary].


-doc """
Matrix To Float List (mtfl): convert a matrix to a flattened list of doubles.
""".
-spec mtfl(m()) -> [float()].
mtfl(#matrix{bin = Binary})->
    [Value || <<Value : 64/float-native>> <= Binary].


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


-doc """
Check if two matrices have the same content.
""".
-spec equals(m(), m())-> boolean().
equals(#matrix{n_cols = NC1, n_rows = NR1, bin = Bin1}, #matrix{n_cols = NC2, n_rows = NR2, bin = Bin2})
when NC1 =:= NC2, NR1 =:= NR2, Bin1 =:= Bin2 ->
    true;
equals(_,_)->
    false.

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

-doc """
Perform element-wise substraction of two matrices, or a number with a matrix.
""".
-spec sub
    (m(), m()) -> m();
    (number(), m()) -> m();
    (m(), number()) -> m().
sub(L, R) ->
    element_wise( fun(A,B) -> A - B end, L , R).


-doc """
Perform element-wise division of two matrices, or a number with a matrix.
""".
-spec divide
    (m(), m()) -> m();
    (number(), m()) -> m();
    (m(), number()) -> m().
divide(L, R) ->
    element_wise( fun(A,B) -> A / B end, L , R).


-doc """
If L or R is a number, perform element-wise multiplication of the matrix by the number.
Otherwise, perform the multiplication of matrices if they have matching sizes.
""".
-spec mult
    (m(), m()) -> m();
    (number(), m()) -> m();
    (m(), number()) -> m().
mult(L, R) when is_number(L); is_number(R) ->
    element_wise( fun(A,B) -> A * B end, L , R).

%% Matrix multiplication.
%mult(A,B) when is_number(B) -> '*_num'(A,B);
%mult(A,B) -> '*_matrix'(A,B).

'*_num'(_,_)->
    nif_not_loaded.

'*_matrix'(_, _)->
    nif_not_loaded.


%% build a null matrix of size NxM
zeros(_, _) ->
    nif_not_loaded.

%%Returns an Identity matrix NxN.
eye(_)->
    nif_not_loaded.

%Returns the transpose of the given square matrix.
transpose(_)->
    nif_not_loaded.

%Returns the inverse of asked square matrix.
inv(_)->
    nif_not_loaded.


%------CBLAS--------

%nrm2
%Calculates the squared root of the sum of the squared contents.
nrm2(_)->
    nif_not_loaded.

% : dot product of two vectors
% Arguments: vector x, vector y.
%   x and y are matrices
% Returns the dot product of all the coordinates of X,Y.
vec_dot(_, _)->
    nif_not_loaded.

% dgemm: A dot B
% Arguments: Matrix A, Matrix B.
%   alpha, beta: numbers (float or ints) used as doubles.
%   A,B,C: matrices.
% Returns the matrice resulting of the operations alpha * A * B + beta * C.
dot(_,_)->
    nif_not_loaded.
