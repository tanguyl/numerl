-module(numerl_contract_tests).
-include_lib("eunit/include/eunit.hrl").
-include("numerl.hrl").

backends() ->
Base = [erl],
case numerl:is_nif_loaded() of
    true  -> [nif | Base];
    false -> Base
end.

contract_test_() ->
Backends = backends(),
[
    {
        atom_to_list(Backend) ++ " backend",
        {
            foreach,
            fun() -> setup_backend(Backend) end,
            fun(PrevState) -> cleanup_backend(PrevState) end,
            [
                fun test_matrix_and_indexing/0,
                fun test_eye_and_zeros/0,
                fun test_elementwise_ops/0,
                fun test_transpose_and_conversions/0,
                fun test_vector_and_matrix_ops/0,
                fun test_eval/0
            ]
        }
    }
    || Backend <- Backends
].

setup_backend(Backend) ->
PrevEnabled = numerl:is_nif_enabled(),
case Backend of
    nif ->
        ok = numerl:enable_nif();
    erl ->
        ok = numerl:disable_nif()
end,
PrevEnabled.

cleanup_backend(PrevEnabled) ->
case PrevEnabled of
    true  -> _ = numerl:enable_nif();
    false -> _ = numerl:disable_nif()
end,
ok.

test_matrix_and_indexing() ->
    M = numerl:matrix([[1, 2, 3], [4, 5, 6]]),
    ?assertEqual(1.0, numerl:get(1, 1, M)),
    ?assertEqual(6.0, numerl:get(2, 3, M)),
    ?assertEqual(numerl:at(M, 4), numerl:at(4, M)),
    ?assertEqual([1.0, 2.0, 3.0, 4.0, 5.0, 6.0], numerl:mtfl(M)),
    ?assertEqual([1, 2, 3, 4, 5, 6], numerl:mtfli(M)),
    ?assert(numerl:equals(M, M)),
    ?assertError(badarg, numerl:matrix([[1, 2], [3]])).

test_eye_and_zeros() ->
    I3 = numerl:eye(3),
    ?assertEqual(1.0, numerl:get(1, 1, I3)),
    ?assertEqual(0.0, numerl:get(1, 2, I3)),
    Z = numerl:zeros(2, 3),
    ?assertEqual([0.0, 0.0, 0.0, 0.0, 0.0, 0.0], numerl:mtfl(Z)).

test_elementwise_ops() ->
    A = numerl:matrix([[2.0, 4.0], [6.0, 8.0]]),
    B = numerl:matrix([[1.0, 2.0], [3.0, 4.0]]),
    ?assert(numerl:equals(numerl:matrix([[3.0, 6.0], [9.0, 12.0]]), numerl:add(A, B))),
    ?assert(numerl:equals(numerl:matrix([[1.0, 2.0], [3.0, 4.0]]), numerl:sub(A, B))),
    ?assert(numerl:equals(numerl:matrix([[2.0, 8.0], [18.0, 32.0]]), numerl:mult(A, B))),
    ?assert(numerl:equals(numerl:matrix([[2.0, 2.0], [2.0, 2.0]]), numerl:divide(A, B))),
    %% Fun escape hatch always uses Erlang backend
    Custom = numerl:element_wise(fun(X, Y) -> X + Y * 10.0 end, A, B),
    ?assert(numerl:equals(numerl:matrix([[12.0, 24.0], [36.0, 48.0]]), Custom)).

test_transpose_and_conversions() ->
    M = numerl:matrix([[1.0, 2.0, 3.0], [4.0, 5.0, 6.0]]),
    MT = numerl:transpose(M),
    ?assertEqual(numerl:get(1, 2, M), numerl:get(2, 1, MT)),
    R2 = numerl:row(2, M),
    C3 = numerl:col(3, M),
    ?assertEqual([4.0, 5.0, 6.0], numerl:mtfl(R2)),
    ?assertEqual([3.0, 6.0], numerl:mtfl(C3)).

test_vector_and_matrix_ops() ->
    V1 = numerl:matrix([[3.0, 4.0]]),
    V2 = numerl:matrix([[1.0], [2.0]]),
    ?assert(abs(numerl:nrm2(V1) - 5.0) < 1.0e-9),
    ?assert(abs(numerl:vec_dot(V1, V2) - 11.0) < 1.0e-9),

    A = numerl:matrix([[1.0, 2.0], [3.0, 4.0]]),
    B = numerl:matrix([[2.0, 0.0], [1.0, 2.0]]),
    AB = numerl:dot(A, B),
    ?assert(numerl:equals(numerl:matrix([[4.0, 4.0], [10.0, 8.0]]), AB)),

    %% Round-trip inverse check: A * inv(A) ≈ I
    InvA = numerl:inv(A),
    Prod = numerl:dot(A, InvA),
    assert_close_matrix(numerl:eye(2), Prod, 1.0e-6).

test_eval() ->
    A = numerl:matrix([[1.0, 1.0], [1.0, 1.0]]),
    B = numerl:matrix([[2.0, 2.0], [2.0, 2.0]]),
    C = numerl:matrix([[1.0, 0.0], [0.0, 1.0]]),
    Res = numerl:eval([A, add, B, sub, C]),
    ?assert(numerl:equals(numerl:matrix([[2.0, 3.0], [3.0, 2.0]]), Res)).

assert_close_matrix(Expected, Actual, Tol) ->
    ExpList = numerl:mtfl(Expected),
    ActList = numerl:mtfl(Actual),
    ?assertEqual(length(ExpList), length(ActList)),
    lists:foreach(
        fun({E, A}) -> ?assert(abs(E - A) =< Tol) end,
        lists:zip(ExpList, ActList)
    ).

parity_test_() ->
    case numerl:is_nif_loaded() of
        false -> [];
        true ->
            fun() ->
                Prev = numerl:is_nif_enabled(),
                try
                    numerl:disable_nif(),
                    A = numerl:rnd_matrix(6),
                    B = numerl:rnd_matrix(6),
                    ErlDot = numerl:dot(A, B),
                    ErlInv = numerl:inv(A),
                    ErlNrm = numerl:nrm2(numerl:row(1, A)),

                    numerl:enable_nif(),
                    NifDot = numerl:dot(A, B),
                    NifInv = numerl:inv(A),
                    NifNrm = numerl:nrm2(numerl:row(1, A)),

                    assert_close_matrix(ErlDot, NifDot, 1.0e-9),
                    assert_close_matrix(ErlInv, NifInv, 1.0e-7),
                    ?assert(abs(ErlNrm - NifNrm) =< 1.0e-9)
                after
                    case Prev of
                        true  -> _ = numerl:enable_nif();
                        false -> _ = numerl:disable_nif()
                    end
                end
            end
    end.
