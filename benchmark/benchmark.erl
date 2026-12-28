-module(benchmark).

-export([run/0, random_list/1]).

-type shape() :: {pos_integer()} | {pos_integer(), pos_integer()} | {pos_integer(), pos_integer(), pos_integer()}.

-record(benchmark_result, {
    name :: string(),
    shape :: shape(),
    ms :: float()
}).

-record(bench_case, {
    name :: string(),
    shapes :: [shape()],
    arg_builder :: fun((shape()) -> [term()]),
    runner :: fun(([term()], pos_integer()) -> term()),
    n_executions :: pos_integer()
}).

%% --- Shape generators ---

shape_row_generator(MinValue, MaxValue, Step) when MinValue =< MaxValue ->
    [{1, V} || V <- lists:seq(MinValue, MaxValue, Step)].

shape_column_generator(MinValue, MaxValue, Step) when MinValue =< MaxValue ->
    [{V, 1} || V <- lists:seq(MinValue, MaxValue, Step)].

shape_square_generator(1, MinValue, MaxValue, Step) when MinValue =< MaxValue ->
    [{V} || V <- lists:seq(MinValue, MaxValue, Step)];
shape_square_generator(2, MinValue, MaxValue, Step) when MinValue =< MaxValue ->
    [{V, V} || V <- lists:seq(MinValue, MaxValue, Step)];
shape_square_generator(3, MinValue, MaxValue, Step) when MinValue =< MaxValue ->
    [{V, V, V} || V <- lists:seq(MinValue, MaxValue, Step)].

%% --- Data generators ---

%% Fixed: returns [[float()]] (N rows, M cols)
random_list({N, M}) ->
    [[rand:uniform() || _ <- lists:seq(1, M)] || _ <- lists:seq(1, N)].

random_matrix({Rows, Cols}) ->
    numerl:matrix(random_list({Rows, Cols})).

%% Slightly diagonally dominant so inv/1 is well-conditioned on random inputs
random_invertible_matrix({N, N}) ->
    Base = random_list({N, N}),
    Rows = [
        [case I =:= J of
            true  -> Val + float(N);
            false -> Val
        end || {J, Val} <- lists:zip(lists:seq(1, N), Row)]
        || {I, Row} <- lists:zip(lists:seq(1, N), Base)
    ],
    numerl:matrix(Rows).

%% --- Runners ---

run_apply(_Fun, _Args, 0) ->
    ok;
run_apply(Fun, Args, N) when N > 0 ->
    _ = erlang:apply(Fun, Args),
    run_apply(Fun, Args, N - 1).

run_case(#bench_case{
    name = _Name,
    shapes = [],
    arg_builder = _Build,
    runner = _Runner,
    n_executions = _N
}) ->
    [];
run_case(#bench_case{
    name = Name,
    shapes = [First | _] = Shapes,
    arg_builder = BuildArgs,
    runner = Runner,
    n_executions = NExec
}) ->
    %% Warmup on first shape
    WarmArgs = BuildArgs(First),
    _ = Runner(WarmArgs, 5),

    [begin
        Args = BuildArgs(Shape),
        {Us, _} = timer:tc(fun() -> Runner(Args, NExec) end),
        #benchmark_result{
            name = Name,
            shape = Shape,
            ms = Us / (1000 * NExec)
        }
    end || Shape <- Shapes].

%% --- Suite ---

cases() ->
    SizesSmall = shape_square_generator(2, 1, 10, 1),
    SizesMed   = [{1, 1}, {2, 2}, {5, 5}, {10, 10}, {20, 20}, {50, 50}],
    VecCols    = shape_row_generator(1, 50, 5),
    VecRows    = shape_column_generator(1, 50, 5),
    AddFn      = fun(A, B) -> A + B end,

    [
        %% Construction & conversion
        #bench_case{
            name = "matrix/1 (square)",
            shapes = SizesSmall,
            arg_builder = fun(S) -> [random_list(S)] end,
            runner = fun(Args, N) -> run_apply(fun numerl:matrix/1, Args, N) end,
            n_executions = 500
        },
        #bench_case{
            name = "matrix/1 (row)",
            shapes = VecCols,
            arg_builder = fun(S) -> [random_list(S)] end,
            runner = fun(Args, N) -> run_apply(fun numerl:matrix/1, Args, N) end,
            n_executions = 500
        },
        #bench_case{
            name = "matrix/1 (col)",
            shapes = VecRows,
            arg_builder = fun(S) -> [random_list(S)] end,
            runner = fun(Args, N) -> run_apply(fun numerl:matrix/1, Args, N) end,
            n_executions = 500
        },
        #bench_case{
            name = "rnd_matrix/1",
            shapes = shape_square_generator(1, 1, 20, 2),
            arg_builder = fun({N}) -> [N] end,
            runner = fun(Args, N) -> run_apply(fun numerl:rnd_matrix/1, Args, N) end,
            n_executions = 200
        },
        #bench_case{
            name = "eye/1",
            shapes = shape_square_generator(1, 1, 50, 10),
            arg_builder = fun({N}) -> [N] end,
            runner = fun(Args, N) -> run_apply(fun numerl:eye/1, Args, N) end,
            n_executions = 500
        },
        #bench_case{
            name = "zeros/2",
            shapes = SizesMed,
            arg_builder = fun({R, C}) -> [R, C] end,
            runner = fun(Args, N) -> run_apply(fun numerl:zeros/2, Args, N) end,
            n_executions = 500
        },
        #bench_case{
            name = "mtfl/1",
            shapes = SizesMed,
            arg_builder = fun(S) -> [random_matrix(S)] end,
            runner = fun(Args, N) -> run_apply(fun numerl:mtfl/1, Args, N) end,
            n_executions = 500
        },
        #bench_case{
            name = "mtfli/1",
            shapes = SizesMed,
            arg_builder = fun(S) -> [random_matrix(S)] end,
            runner = fun(Args, N) -> run_apply(fun numerl:mtfli/1, Args, N) end,
            n_executions = 500
        },

        %% Indexing & slicing
        #bench_case{
            name = "get/3",
            shapes = SizesMed,
            arg_builder = fun({R, C} = S) -> [max(1, R div 2), max(1, C div 2), random_matrix(S)] end,
            runner = fun(Args, N) -> run_apply(fun numerl:get/3, Args, N) end,
            n_executions = 1000
        },
        #bench_case{
            name = "at/2",
            shapes = SizesMed,
            arg_builder = fun({R, C} = S) -> [random_matrix(S), max(1, (R * C) div 2)] end,
            runner = fun(Args, N) -> run_apply(fun numerl:at/2, Args, N) end,
            n_executions = 1000
        },
        #bench_case{
            name = "row/2",
            shapes = SizesMed,
            arg_builder = fun({R, _C} = S) -> [max(1, R div 2), random_matrix(S)] end,
            runner = fun(Args, N) -> run_apply(fun numerl:row/2, Args, N) end,
            n_executions = 500
        },
        #bench_case{
            name = "col/2",
            shapes = SizesMed,
            arg_builder = fun({_R, C} = S) -> [max(1, C div 2), random_matrix(S)] end,
            runner = fun(Args, N) -> run_apply(fun numerl:col/2, Args, N) end,
            n_executions = 500
        },

        %% Comparisons & element-wise ops
        #bench_case{
            name = "equals/2",
            shapes = SizesMed,
            arg_builder = fun(S) -> M = random_matrix(S), [M, M] end,
            runner = fun(Args, N) -> run_apply(fun numerl:equals/2, Args, N) end,
            n_executions = 500
        },
        #bench_case{
            name = "element_wise/3",
            shapes = SizesMed,
            arg_builder = fun(S) -> [AddFn, random_matrix(S), random_matrix(S)] end,
            runner = fun(Args, N) -> run_apply(fun numerl:element_wise/3, Args, N) end,
            n_executions = 200
        },
        #bench_case{
            name = "add/2 (mat+mat)",
            shapes = SizesMed,
            arg_builder = fun(S) -> [random_matrix(S), random_matrix(S)] end,
            runner = fun(Args, N) -> run_apply(fun numerl:add/2, Args, N) end,
            n_executions = 500
        },
        #bench_case{
            name = "sub/2 (mat-mat)",
            shapes = SizesMed,
            arg_builder = fun(S) -> [random_matrix(S), random_matrix(S)] end,
            runner = fun(Args, N) -> run_apply(fun numerl:sub/2, Args, N) end,
            n_executions = 500
        },
        #bench_case{
            name = "mult/2 (mat*mat)",
            shapes = SizesMed,
            arg_builder = fun(S) -> [random_matrix(S), random_matrix(S)] end,
            runner = fun(Args, N) -> run_apply(fun numerl:mult/2, Args, N) end,
            n_executions = 500
        },
        #bench_case{
            name = "divide/2 (mat/mat)",
            shapes = SizesMed,
            arg_builder = fun(S) -> [random_matrix(S), random_matrix(S)] end,
            runner = fun(Args, N) -> run_apply(fun numerl:divide/2, Args, N) end,
            n_executions = 500
        },

        %% Linear algebra
        #bench_case{
            name = "transpose/1",
            shapes = SizesMed,
            arg_builder = fun(S) -> [random_matrix(S)] end,
            runner = fun(Args, N) -> run_apply(fun numerl:transpose/1, Args, N) end,
            n_executions = 500
        },
        #bench_case{
            name = "inv/1",
            shapes = shape_square_generator(2, 1, 10, 1),
            arg_builder = fun(S) -> [random_invertible_matrix(S)] end,
            runner = fun(Args, N) -> run_apply(fun numerl:inv/1, Args, N) end,
            n_executions = 100
        },
        #bench_case{
            name = "nrm2/1",
            shapes = VecCols,
            arg_builder = fun(S) -> [random_matrix(S)] end,
            runner = fun(Args, N) -> run_apply(fun numerl:nrm2/1, Args, N) end,
            n_executions = 500
        },
        #bench_case{
            name = "vec_dot/2",
            shapes = VecCols,
            arg_builder = fun(S) -> [random_matrix(S), random_matrix(S)] end,
            runner = fun(Args, N) -> run_apply(fun numerl:vec_dot/2, Args, N) end,
            n_executions = 500
        },
        #bench_case{
            name = "dot/2",
            shapes = [{2, 2}, {5, 5}, {10, 10}, {20, 20}, {30, 30}],
            arg_builder = fun(S) -> [random_matrix(S), random_matrix(S)] end,
            runner = fun(Args, N) -> run_apply(fun numerl:dot/2, Args, N) end,
            n_executions = 100
        },

        %% Expression evaluator
        #bench_case{
            name = "eval/1 (A + B - C)",
            shapes = [{2, 2}, {5, 5}, {10, 10}, {20, 20}],
            arg_builder = fun(S) ->
                A = random_matrix(S),
                B = random_matrix(S),
                C = random_matrix(S),
                [[A, add, B, sub, C]]
            end,
            runner = fun(Args, N) -> run_apply(fun numerl:eval/1, Args, N) end,
            n_executions = 200
        }
    ].

run() ->
    Cases = cases(),

    _ = numerl:enable_nif(),
    write_results_csv("benchmark/results_nif.csv", lists:flatmap(fun run_case/1, Cases)),

    _ = numerl:disable_nif(),
    write_results_csv("benchmark/results_erl.csv", lists:flatmap(fun run_case/1, Cases)).

write_results_csv(Path, Results) ->
    Header = "name,shape,ms\n",
    Rows = [format_result_row(R) || R <- Results],
    file:write_file(Path, [Header | Rows]).

format_result_row(#benchmark_result{name = Name, shape = Shape, ms = Ms}) ->
    [
        csv_quote(Name), ",",
        csv_quote(format_shape(Shape)), ",",
        io_lib:format("~.6f", [Ms]), "\n"
    ].

format_shape(Shape) when is_tuple(Shape) ->
    Dims = [integer_to_list(D) || D <- tuple_to_list(Shape)],
    string:join(Dims, "x").

csv_quote(Str) when is_list(Str) ->
    Escaped = string:replace(Str, "\"", "\"\"", all),
    ["\"", Escaped, "\""].
