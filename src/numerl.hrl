-record(matrix, {
    n_rows :: non_neg_integer(),
    n_cols :: non_neg_integer(),
    bin    :: binary()
}).

-type m() :: #matrix{}.
