-module(numerl).
-on_load(init/0).
-export([ eval/1, eye/1, zeros/2, equals/2, add/2, sub/2,mult/2, divide/2, matrix/1, rnd_matrix/1, get/3, at/2, mtfli/1, mtil/1, mtfl/1, row/2, col/2, transpose/1, inv/1, nrm2/1, vec_dot/2, dot/2]).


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

%%Equality test between matrixes.
equals(#matrix{n_cols = NC1, n_rows = NR1, bin = Bin1}, #matrix{n_cols = NC2, n_rows = NR2, bin = Bin2})
when NC1 =:= NC2, NR1 =:= NR2, Bin1 =:= Bin2 ->
    true;
equals(_,_)->
    false.


%%Addition of matrix.
add(_, _) ->
    nif_not_loaded.


%%Subtraction of matrix.
sub(_, _) ->
    nif_not_loaded.


%% Matrix multiplication.
mult(A,B) when is_number(B) -> '*_num'(A,B);
mult(A,B) -> '*_matrix'(A,B).

'*_num'(_,_)->
    nif_not_loaded.

'*_matrix'(_, _)->
    nif_not_loaded.

%Matrix division by a number
divide(_,_)->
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
