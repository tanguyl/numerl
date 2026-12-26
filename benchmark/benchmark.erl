-module(benchmark).

-export([random_list/1, run/0]).

-type shape() :: {pos_integer()} | {pos_integer(), pos_integer()} | {pos_integer(), pos_integer(), pos_integer()}.

-record(argument_generator, {
    shapes :: list(shape()),
    generator :: fun((shape()) -> [tuple()])
}).

-record(execution_accumulator, {
    accumulator:: fun((fun((...) -> term()))-> term()),
    n_executions:: pos_integer()
}).

-record(benchable, {
    name :: string(),
    function :: fun((...) -> term()),
    argument_generator :: #argument_generator{},
    execution_accumulator:: #execution_accumulator{}
}).

-record(benchmark_result, {
    name :: string(),
    shape :: shape(),
    ms :: float()
}).


-doc """
Generates a list of shapes with given constraints:
NDimensions (1 -> {..}, 2 -> {..,..}, 3 -> {..,..,..})
All matching values ({1,1}, {2,2}, ...)
With values in [MinValue, MaxValue].
""".
-spec shape_square_generator(pos_integer(), pos_integer(), pos_integer()) -> [tuple()].
shape_square_generator(NDimensions, MinValue, MaxValue)
  when is_integer(NDimensions), NDimensions >= 1,
       is_integer(MinValue), is_integer(MaxValue),
       MinValue =< MaxValue ->
    [list_to_tuple(lists:duplicate(NDimensions, V))|| V <- lists:seq(MinValue, MaxValue)].

-doc """
Generates a list of shapes with given constraints:
NDimensions (1 -> {..}, 2 -> {..,..}, 3 -> {..,..,..}) with values
in [MinValue, MaxValue].
""".
-spec shape_full_generator(pos_integer(), pos_integer(), pos_integer()) -> [tuple()].
shape_full_generator(NDimensions, MinValue, MaxValue)
  when is_integer(NDimensions), NDimensions >= 1,
       is_integer(MinValue), is_integer(MaxValue),
       MinValue =< MaxValue ->
    Values = lists:seq(MinValue, MaxValue),
    [list_to_tuple(Combo) || Combo <- cartesian_product(Values, NDimensions)].

%% Cartesian product of `Values` repeated `N` times (list of lists)
cartesian_product(_Values, 0) ->
    [[]];
cartesian_product(Values, N) when N > 0 ->
    [[X | Rest] || X <- Values, Rest <- cartesian_product(Values, N - 1)].


-doc """
Generates a random list of lists (inner size M, outer size N).
""".
-spec random_list(tuple()) -> list().
random_list({N,M}) ->
    [
        [
            [rand:uniform() || _ <- lists:seq(1,M)] || _ <- lists:seq(1,N)
        ]
    ].

-doc """
Generates a random matrix of given shape.
""".
-spec random_square_matrix(tuple()) -> list().
random_square_matrix({Size}) ->
    lists:map(fun numerl:matrix/1, random_list({Size, Size})).

-doc """
Run a benchmark.
""".
bench(#benchable{
    name = Name,
    argument_generator = #argument_generator{shapes = Shapes, generator = Gen},
    execution_accumulator = #execution_accumulator{accumulator = Accumulator, n_executions = NExecutions}
}) ->
    % Warmup: call multiple times F
    _ = [timer:tc(Accumulator, Gen(lists:nth(1, Shapes))) || _ <- lists:seq(1,5)],

    lists:map(
        fun (Shape) ->
            {Us, _} = timer:tc(Accumulator, Gen(Shape)),
            #benchmark_result{
                name = Name,
                shape = Shape,
                ms = Us/(1000 * NExecutions)
            }
        end,
        Shapes
    ).


%run_1(Fct) ->
%    fun(Arg0) -> Fct(Arg0) end.


%run_10(Fct) ->
%    fun (Arg0) ->
%        Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0)
%    end.

execution_accumulator_100(Fct) ->
    #execution_accumulator{
        accumulator =
        fun (Arg0) ->
            Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0),
            Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0),
            Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0),
            Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0),
            Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0),
            Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0),
            Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0),
            Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0),
            Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0),
            Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0)
        end,
        n_executions = 100
    }.


execution_accumulator_500(Fct) ->
    #execution_accumulator{
        accumulator =
        fun (Arg0) ->
            Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0),
            Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0),
            Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0),
            Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0),
            Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0),
            Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0),
            Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0),
            Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0),
            Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0),
            Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0),
            Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0),
            Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0),
            Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0),
            Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0),
            Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0),
            Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0),
            Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0),
            Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0),
            Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0),
            Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0),
            Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0),
            Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0),
            Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0),
            Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0),
            Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0),
            Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0),
            Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0),
            Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0),
            Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0),
            Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0),
            Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0),
            Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0),
            Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0),
            Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0),
            Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0),
            Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0),
            Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0),
            Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0),
            Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0),
            Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0),
            Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0),
            Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0),
            Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0),
            Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0),
            Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0),
            Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0),
            Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0),
            Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0),
            Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0),
            Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0), Fct(Arg0)
        end,
        n_executions = 500
    }.


run()->
    Benchables = [
        #benchable{
            name = "Matrix generator",
            execution_accumulator = execution_accumulator_500(fun numerl:matrix/1),
            argument_generator = #argument_generator{shapes = shape_square_generator(2, 1, 10), generator = fun random_list/1}
        },

        #benchable{
            name = "Inversion",
            execution_accumulator = execution_accumulator_100(fun numerl:inv/1),
            argument_generator = #argument_generator{shapes = shape_full_generator(1, 1, 10), generator = fun random_square_matrix/1}
        }
    ],

    numerl:enable_nif(),
    write_results_csv(
        "benchmark/results_nif.csv",
        lists:flatten(
            lists:map(fun bench/1, Benchables))
    ),

    numerl:disable_nif(),
    write_results_csv(
        "benchmark/results_erl.csv",
        lists:flatten(
            lists:map(fun bench/1, Benchables))
    ).


-spec write_results_csv(file:filename_all(), [#benchmark_result{}]) -> ok | {error, term()}.
write_results_csv(Path, Results) ->
    Header = "name,shape,ms\n",
    Rows = [format_result_row(R) || R <- Results],
    file:write_file(Path, [Header | Rows]).

format_result_row(#benchmark_result{name = Name, shape = Shape, ms = Ms}) ->
    NameCsv = csv_quote(Name),
    ShapeCsv = csv_quote(format_shape(Shape)),
    MsStr = io_lib:format("~.6f", [Ms]),
    [NameCsv, ",", ShapeCsv, ",", MsStr, "\n"].

format_shape(Shape) when is_tuple(Shape) ->
    Dims = [integer_to_list(D) || D <- tuple_to_list(Shape)],
    string:join(Dims, "x").

csv_quote(Str) when is_list(Str) ->
    Escaped = string:replace(Str, "\"", "\"\"", all),
    ["\"", Escaped, "\""].
