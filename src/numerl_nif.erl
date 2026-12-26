-module(numerl_nif).
-include("numerl.hrl").

-export([
    init/0,
    matrix/1,
    get/3,
    at/2,
    mtfli/1,
    mtfl/1,
    row/2,
    col/2,
    equals/2,
    add/2,
    sub/2,
    divide/2,
    mult/2,
    transpose/1,
    eye/1,
    zeros/2,
    inv/1,
    nrm2/1,
    vec_dot/2,
    dot/2
]).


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
    SoName = filename:join(Dir, "numerl_nif"),
    erlang:load_nif(SoName, 0).

matrix(_) -> nif_not_loaded.
get(_, _, _) -> nif_not_loaded.
at(_, _) -> nif_not_loaded.
mtfli(_) -> nif_not_loaded.
mtfl(_) -> nif_not_loaded.
row(_, _) -> nif_not_loaded.
col(_, _) -> nif_not_loaded.
equals(_, _) -> nif_not_loaded.
add(_, _) -> nif_not_loaded.
sub(_, _) -> nif_not_loaded.
divide(_, _) -> nif_not_loaded.
mult(_, _) -> nif_not_loaded.
transpose(_) -> nif_not_loaded.
eye(_) -> nif_not_loaded.
zeros(_, _) -> nif_not_loaded.
inv(_) -> nif_not_loaded.
nrm2(_) -> nif_not_loaded.
vec_dot(_,_) -> nif_not_loaded.
dot(_,_) -> nif_not_loaded.
