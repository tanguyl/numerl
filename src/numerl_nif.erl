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
    element_wise/3,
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
    LibBaseName = "numerl_nif",
    PrivDir = code:priv_dir(numerl),
    Lib = filename:join([PrivDir, LibBaseName]),
    erlang:load_nif(Lib, {1.1}).

matrix(A) ->
    io:format("Nif called but not loaded - calling Erlang implementation~n"),
    numerl_erl:matrix(A).
get(A, B, C) ->
    io:format("Nif called but not loaded - calling Erlang implementation~n"),
    numerl_erl:get(A, B, C).
at(A, B) ->
    io:format("Nif called but not loaded - calling Erlang implementation~n"),
    numerl_erl:at(A, B).
mtfli(A) ->
    io:format("Nif called but not loaded - calling Erlang implementation~n"),
    numerl_erl:mtfli(A).
mtfl(A) ->
    io:format("Nif called but not loaded - calling Erlang implementation~n"),
    numerl_erl:mtfl(A).
row(A, B) ->
    io:format("Nif called but not loaded - calling Erlang implementation~n"),
    numerl_erl:row(A, B).
col(A, B) ->
    io:format("Nif called but not loaded - calling Erlang implementation~n"),
    numerl_erl:col(A, B).
equals(A, B) ->
    io:format("Nif called but not loaded - calling Erlang implementation~n"),
    numerl_erl:equals(A, B).
element_wise(A, B, C) ->
    io:format("Nif called but not loaded - calling Erlang implementation~n"),
    numerl_erl:element_wise(A, B, C).
transpose(A) ->
    io:format("Nif called but not loaded - calling Erlang implementation~n"),
    numerl_erl:transpose(A).
eye(A) ->
    io:format("Nif called but not loaded - calling Erlang implementation~n"),
    numerl_erl:eye(A).
zeros(A, B) ->
    io:format("Nif called but not loaded - calling Erlang implementation~n"),
    numerl_erl:zeros(A, B).
inv(A) ->
    io:format("Nif called but not loaded - calling Erlang implementation~n"),
    numerl_erl:inv(A).
nrm2(A) ->
    io:format("Nif called but not loaded - calling Erlang implementation~n"),
    numerl_erl:nrm2(A).
vec_dot(A, B) ->
    io:format("Nif called but not loaded - calling Erlang implementation~n"),
    numerl_erl:vec_dot(A, B).
dot(A, B) ->
    io:format("Nif called but not loaded - calling Erlang implementation~n"),
    numerl_erl:dot(A, B).
