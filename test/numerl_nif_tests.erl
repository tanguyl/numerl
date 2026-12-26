-module(numerl_nif_tests).
-include_lib("eunit/include/eunit.hrl").
-include("numerl.hrl").

issue_16_repeat_test()->
    Loop =
    fun F(0)-> ok;
        F(I)->
            R = [19,22,43,50],
            C = numerl_nif:matrix([[1,2], [3,4]]),
            D = numerl_nif:matrix([[5,6], [7,8]]),
            R = numerl_nif:mtfli(numerl_nif:dot(C,D)),
            F(I-1)
    end,
    Loop(10).

issue_16_dot_test()->
    C = numerl_nif:matrix([[1,2], [3,4]]),
    D = numerl_nif:matrix([[5], [6]]),
    R = numerl_nif:dot(C,D),
    [17.0,39.0] = numerl_nif:mtfl(R).

matrix_test() ->
    M0 = [[1.0, 0.0], [0.0, 1.0]],
    _ = numerl_nif:matrix(M0),
    ?assertError(badarg, numerl_nif:matrix([[1.0], [1.0, 2.0]])),   % Matrix with mismatched dimensions.
    ?assertError(badarg, numerl_nif:matrix([[1.0, abc]])).          % Matrix with non number elements.

get_test() ->
    %Testing access on square matrix
    M0 = [[1.0, 2.0], [3.0, 4.0]],
    CM0 = numerl_nif:matrix(M0),
    V00 = 1.0,
    V00 = numerl_nif:get(1,1,CM0),

    V11 = 4.0,
    V11 = numerl_nif:get(2,2,CM0),

    V01 = 2.0,
    V01 = numerl_nif:get(1,2,CM0),

    V10 = 3.0,
    V10 = numerl_nif:get(2,1, CM0).

at_test()->
    +0.0 = numerl_nif:at(numerl_nif:matrix([[1,0]]), 2),
    2.0 = numerl_nif:at(numerl_nif:matrix([[2,3,4]]), 1).
    %3.0 = numerl_nif:at(2, numerl_nif:matrix([[2,3,4]])).

mtfli_test()->
    [1,2,3] = numerl_nif:mtfli(numerl_nif:matrix([[1.1, 2.9, 3]])).

mtfl_test()->
    [1.1,2.1,3.4] = numerl_nif:mtfl(numerl_nif:matrix([[1.1, 2.1, 3.4]])).


row_test() ->
    M0 = [[1.0, 2.0], [3.0, 4.0]],
    R0 = [[3.0, 4.0]],
    CM0 = numerl_nif:matrix(M0),
    CR0 = numerl_nif:matrix(R0),
    true = numerl_nif:equals(CR0, numerl_nif:row(2, CM0)).


col_test() ->
    M0 = [[1.0, 2.0], [3.0, 4.0]],
    C0 = [[2.0], [4.0]],
    CM0 = numerl_nif:matrix(M0),
    CC0 = numerl_nif:matrix(C0),
    true = numerl_nif:equals(CC0, numerl_nif:col(2, CM0)).


equal_test() ->
    M0 = [[1.0, 2.0], [3.0, 4.0]],
    M1 = [[1.0, 2.0]],
    M2 = [[1.0], [2.0]],
    CM0 = numerl_nif:matrix(M0),
    CM1 = numerl_nif:matrix(M1),
    CM2 = numerl_nif:matrix(M2),
    true = numerl_nif:equals(CM1, CM1),
    true = numerl_nif:equals(CM0, CM0),
    false = numerl_nif:equals(CM1, CM2),
    false = numerl_nif:equals(CM0, CM2),
    false = numerl_nif:equals(CM0, CM1),
    false = numerl_nif:equals(CM0,1).


zero_test() ->
    CM0 = numerl_nif:zeros(1,5),
    +0.0 = numerl_nif:get(1, 5, CM0).

eye_test() ->
    CM0 = numerl_nif:eye(5),
    M0 = numerl_nif:get(5,5,CM0),
    M0 = 1.0,
    M0 = numerl_nif:get(1,1,CM0),
    M0 = numerl_nif:get(2,2,CM0),
    M0 = numerl_nif:get(4,4,CM0).


add_test()->
     CM0 = numerl_nif:matrix([[1, 2], [3, 4]]),
     CM1 = numerl_nif:matrix([[2, 4], [6, 8]]),
     CM3 = numerl_nif:matrix([[2, 3], [4, 5]]),
     true = numerl_nif:equals(CM1, numerl_nif:add(CM0, CM0)),
     true = numerl_nif:equals(CM3, numerl_nif:add(CM0,1)).


sub_test()->
     CM0 = numerl_nif:matrix([[1, 2], [3, 4]]),
     CM1 = numerl_nif:matrix([[2, 4], [6, 8]]),
     CM3 = numerl_nif:matrix([[-1, -2], [-3, -4]]),
     CM4 = numerl_nif:matrix([[0, 1], [2, 3]]),
     true = numerl_nif:equals(CM3, numerl_nif:sub(CM0, CM1)),
     true = numerl_nif:equals(CM4, numerl_nif:sub(CM0,1)).

mult_test()->
    CM0 = numerl_nif:matrix([[1, 2], [3, 4]]),
    CM1 = numerl_nif:matrix([[2, 4], [6, 8]]),
    CM3 = numerl_nif:matrix([[2, 8], [18, 32]]),
    CM4 = numerl_nif:matrix([[2, 4], [6, 8]]),
    true = numerl_nif:equals(CM3, numerl_nif:mult(CM0, CM1)),
    true = numerl_nif:equals(CM4, numerl_nif:mult(CM0,2)).

divide_test()->
    CM0 = numerl_nif:matrix([[1, 2], [3, 4]]),
    CM1 = numerl_nif:matrix([[2, 4], [6, 8]]),
    CM3 = numerl_nif:matrix([[0.5, 0.5], [0.5, 0.5]]),
    CM4 = numerl_nif:matrix([[0.5, 1], [1.5, 2]]),
    true = numerl_nif:equals(CM3, numerl_nif:divide(CM0, CM1)),
    true = numerl_nif:equals(CM4, numerl_nif:divide(CM0,2)),
    badarith =
    try
        numerl_nif:divide(numerl_nif:matrix([[1]]), 0),
        no_error
    catch
        error:badarith -> badarith
    end,
    badarith =
    try
        numerl_nif:divide(numerl_nif:matrix([[1],[2]]), numerl_nif:matrix([[1],[0]])),
        no_error
    catch
        error:badarith -> badarith
    end.

transpose_test() ->
    CM0 = numerl_nif:matrix([[1,2],[3,4]]),
    CM1 = numerl_nif:matrix([[1,3],[2,4]]),
    CM2 = numerl_nif:matrix([[1,2]]),
    CM3 = numerl_nif:matrix([[1],[2]]),

    numerl_nif:equals(CM1, numerl_nif:transpose(CM0)),
    numerl_nif:equals(CM0, numerl_nif:transpose(CM1)),
    numerl_nif:equals(CM2, numerl_nif:transpose(CM3)),
    numerl_nif:equals(CM3, numerl_nif:transpose(CM2)).


tr_test() ->
    CM0 = numerl_nif:eye(2),
    CM0 = numerl_nif:transpose(CM0),
    CM1 = numerl_nif:matrix([[1.0, 2.0],[3.0, 4.0]]),
    CM2 = numerl_nif:matrix([[1.0, 3.0], [2.0, 4.0]]),
    CM3 = numerl_nif:matrix([[1.0, 2.0]]),
    true = numerl_nif:equals(CM3, numerl_nif:transpose(numerl_nif:matrix([[1.0], [2.0]]))),
    CM1 = numerl_nif:transpose(CM2).

inv_test() ->
    F = fun()->
        N = rand:uniform(20),
        M = numerl_nif:add(numerl:rnd_matrix(N), numerl_nif:mult(numerl_nif:eye(N), 4)),
        M_inv = numerl_nif:inv(M),
        numerl_nif:equals(numerl_nif:dot(M, M_inv), numerl_nif:eye(N))
    end,
    Results = [F() || _ <- lists:seq(1,10)],
    false = lists:member(false, Results).


vec_dot_test() ->
    Incs = numerl_nif:matrix([[1, 2, 3, 4]]),
    Ones = numerl_nif:matrix([[1], [1], [1], [1]]),
    10.0 = numerl_nif:vec_dot(Incs, Ones),
    30.0 = numerl_nif:vec_dot(Incs, Incs),
    4.0 = numerl_nif:vec_dot(Ones, Ones).

nrm2_test() ->
    4.0 = numerl_nif:nrm2(numerl_nif:matrix([[4]])),
    4.0 = numerl_nif:nrm2(numerl_nif:matrix([[2,2,2,1,1,1,1]])),
    4.0 = numerl_nif:nrm2(numerl_nif:transpose(numerl_nif:matrix([[2,2,2,1,1,1,1]]))).

dot_test()->
    A = numerl_nif:matrix([[1,2]]),
    B = numerl_nif:matrix([[3,4], [5,6]]),
    true = numerl_nif:equals(numerl_nif:matrix([[13, 16]]), numerl_nif:dot(A,B)).

memleak_test()->
    %For input matrices of size 10: run all function once, check memory, run a couple more times, check if memory increase.
    N = 10,
    AllFcts = fun()->
        M = numerl:rnd_matrix(N),
        V = M#matrix{n_cols = 1},
        _ = numerl_nif:at(M,1),
        _ = numerl_nif:mtfli(M),
        _ = numerl_nif:mtfl(M),
        _ = numerl_nif:equals(M,M),
        _ = numerl_nif:add(M,M),
        _ = numerl_nif:add(M,2),
        _ = numerl_nif:sub(M,M),
        _ = numerl_nif:sub(M,2),
        _ = numerl_nif:mult(M,M),
        _ = numerl_nif:mult(M,2),
        _ = numerl_nif:divide(M,M),
        _ = numerl_nif:divide(M,2),
        _ = numerl_nif:transpose(M),
        _ = numerl_nif:inv(M),
        _ = numerl_nif:nrm2(V),
        _ = numerl_nif:vec_dot(V,V),
        _ = numerl_nif:dot(M,M)
        end,

    AllFcts(),
    erlang:garbage_collect(),
    {memory, M_first_run} = erlang:process_info(self(), memory),

    AllFcts(), AllFcts(), AllFcts(), AllFcts(),

    erlang:garbage_collect(),
    {memory, M_second_run} = erlang:process_info(self(), memory),

    M_first_run >= M_second_run.
