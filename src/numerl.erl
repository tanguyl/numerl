-module(numerl).
-on_load(init/0).
-include("numerl.hrl").

-export([
    enable_nif/0, disable_nif/0, is_nif_enabled/0, is_nif_loaded/0,
    eval/1,
    eye/1,
    zeros/2,
    equals/2,
    element_wise/3,
    add/2,
    sub/2,
    mult/2,
    divide/2,
    matrix/1,
    rnd_matrix/1,
    get/3,
    at/2,
    mtfli/1,
    mtfl/1,
    row/2,
    col/2,
    transpose/1,
    inv/1,
    nrm2/1,
    vec_dot/2,
    dot/2
]).

-export_type([m/0]).

-define(NIF_ENABLED, {?MODULE, nif_enabled}).
-define(NIF_LOADED, {?MODULE, nif_loaded}).

-spec init() -> ok | {error, term()}.
init() ->
    case numerl_nif:init() of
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

dispatch(Fun, Args) ->
    Mod = case is_nif_enabled() of
        true  -> numerl_nif;
        false -> numerl_erl
    end,
    erlang:apply(Mod, Fun, Args).

%Creates a random matrix.
rnd_matrix(N) ->
    L = [[rand:uniform() || _ <- lists:seq(1, N)] || _ <- lists:seq(1, N)],
    matrix(L).

%Combine multiple functions.
eval([L, O, R | T]) ->
    F = fun numerl:O/2,
    eval([F(L, R) | T]);
eval([Res]) ->
    Res.

-doc """
Creates an `n_rows` by `n_cols` row-major matrix from a list of equal-length number rows.
Raises `badarg` if rows have unequal lengths or contain non-numeric values.
""".
-spec matrix([[number()]]) -> m().
matrix(List) ->
    dispatch(matrix, [List]).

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
at(Matrix, N) ->
    dispatch(at, [Matrix, N]).

-doc """
Matrix To Flattened List of Int (mtil, mtfli): convert a matrix to a flattened list of integers.
""".
-spec mtfli(m()) -> [integer()].
mtfli(#matrix{} = Matrix) ->
    dispatch(mtfli, [Matrix]).

-doc """
Matrix To Flattened List (mtfl): convert a matrix to a flattened list of doubles.
""".
-spec mtfl(m()) -> [float()].
mtfl(Matrix) ->
    dispatch(mtfl, [Matrix]).

-doc """
Returns as a matrix, the N'th row (1-based) of a matrix.
""".
-spec row(pos_integer(), m()) -> m().
row(N, Matrix) ->
    dispatch(row, [N, Matrix]).

-doc """
Returns as a matrix, the N'th column (1-based) of a matrix.
""".
-spec col(pos_integer(), m()) -> m().
col(N, Matrix) ->
    dispatch(col, [N, Matrix]).

-doc """
Check if two matrices have the same content.
""".
-spec equals(m(), m()) -> boolean().
equals(M1, M2) ->
    dispatch(equals, [M1, M2]).

-doc """
Perform the provided function (of float input) element-wise on L,R inputs of matrices / number.
At least one of L or R needs to be a matrix.
""".
-spec element_wise
    (fun((float(), float()) -> float()), m(), m()) -> m();
    (fun((float(), float()) -> float()), float(), m()) -> m();
    (fun((float(), float()) -> float()), m(), float()) -> m().
element_wise(F, L, R) ->
    numerl_erl:element_wise(F, L, R).

-doc """
Perform element-wise addition of two matrices, or a number with a matrix.
""".
-spec add
    (m(), m()) -> m();
    (number(), m()) -> m();
    (m(), number()) -> m().
add(L, R) when is_number(L) ->
    dispatch(add, [R, L]);
add(L,R) ->
    dispatch(add, [L,R]).

-doc """
Perform element-wise substraction of two matrices, or a number with a matrix.
""".
-spec sub
    (m(), m()) -> m();
    (number(), m()) -> m();
    (m(), number()) -> m().
sub(L, R) when is_number(L) ->
    dispatch(sub, [R, L]);
sub(L,R) ->
    dispatch(sub, [L,R]).

-doc """
Perform element-wise division of two matrices, or a number with a matrix.
""".
-spec divide
    (m(), m()) -> m();
    (number(), m()) -> m();
    (m(), number()) -> m().
divide(L, R) when is_number(L) ->
    dispatch(divide, [R, L]);
divide(L,R) ->
    dispatch(divide, [L,R]).

-doc """
Perform elment-wise multiplication of two matrices, or a number with a matrix.
""".
-spec mult
    (m(), m()) -> m();
    (number(), m()) -> m();
    (m(), number()) -> m().
mult(L, R) when is_number(L) ->
    dispatch(mult, [R, L]);
mult(L,R) ->
    dispatch(mult, [L,R]).

-doc """
Transposes input matrix.
""".
-spec transpose(m()) -> m().
transpose(Matrix) ->
    dispatch(transpose, [Matrix]).

-doc"""
Returns a square NxN matrix, containing the value 1 on its diagonal and 0 everywhere else.
""".
-spec eye(pos_integer()) -> m().
eye(N) ->
    dispatch(eye, [N]).

-doc"""
Returns a NxM matrix, containing the value 0.
""".
-spec zeros(pos_integer(), pos_integer()) -> m().
zeros(N, M) ->
    dispatch(zeros, [N, M]).

-doc"""
Returns the inverse of input square matrix.
""".
-spec inv(m()) -> m().
inv(Matrix) ->
    dispatch(inv, [Matrix]).

-doc"""
Returns the square root of the squared elements's sum from input vector (matrices of single column or/and single row).
""".
-spec nrm2(m()) -> float().
nrm2(Matrix) ->
    dispatch(nrm2, [Matrix]).

-doc"""
Returns the dot product of vectors L and R (matrices of single column or/and single row).
""".
-spec vec_dot(m(), m()) -> float().
vec_dot(L, R) ->
    dispatch(vec_dot, [L, R]).

-doc """
Perform the dot product / multiplication of two matrices.
""".
-spec dot(m(), m()) -> m().
dot(L, R) ->
    dispatch(dot, [L, R]).
