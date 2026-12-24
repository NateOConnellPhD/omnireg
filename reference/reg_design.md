# Simulated study design

Builds the rows of a simulated study: subjects, optionally within
clusters and measured at several times, with randomized arms (by subject
or by cluster, in a given ratio, exactly balanced), covariates at the
cluster, subject and observation levels, and monotone dropout. The
outcome is then added by
[`reg_simdata()`](https://nateoconnellphd.github.io/omnireg/reference/reg_simdata.md).
Every random part is drawn anew at each call, so a design inside a
data-generating function is re-randomized at every replicate of a
simulation; drawn once outside, it stays fixed. Either way
[`reg_power_sim()`](https://nateoconnellphd.github.io/omnireg/reference/reg_power_sim.md)
refits each replicate on the first one's design when only the response
and fixed-effect variables change (the same clusters, subjects and
times).

## Usage

``` r
reg_design(
  n = NULL,
  clusters = NULL,
  cluster_size = NULL,
  times = NULL,
  arms = NULL,
  allocation = c("individual", "cluster"),
  ratio = NULL,
  covariates = list(),
  cluster_covariates = list(),
  time_covariates = list(),
  dropout = NULL,
  names = list(cluster = "cluster", id = "id", time = "time", arm = "arm")
)
```

## Arguments

- n:

  number of subjects (with `clusters`, the total, spread evenly when
  `cluster_size` is not given)

- clusters:

  number of clusters

- cluster_size:

  subjects per cluster: a number, a vector (one per cluster), or a
  function of the number of clusters returning the sizes (e.g.
  `function(k) 1 + rpois(k, 19)`)

- times:

  measurement times of each subject (repeated measures)

- arms:

  number of arms (2: "control", "treatment") or their labels, the first
  being the reference

- allocation:

  randomize "individual" subjects or whole "cluster"s

- ratio:

  allocation ratio of the arms (default equal)

- covariates:

  named list of subject-level covariates: functions of the number of
  subjects (or, when the first argument is named `d`, of the subjects'
  data so far, e.g. to depend on the arm), constants or vectors

- cluster_covariates:

  named list of cluster-level covariates (functions of the number of
  clusters)

- time_covariates:

  named list of observation-level covariates (functions of the number of
  rows, or of the rows' data)

- dropout:

  probability of dropping out after each time (one value, or one per
  time after the first); dropout is monotone and completely at random;
  for other missingness, remove rows in your own generator

- names:

  names of the cluster, subject, time and arm columns

## Value

a data frame, one row per observation

## Lifecycle

Experimental: new in the development version; validated against exact
results (the power of the t test, parameter recovery), and the interface
may change.

## Examples

``` r
set.seed(1)
# a cluster-randomized trial: 20 clinics of about 15 patients, randomized 1:1, baseline age
reg_design(clusters = 20, cluster_size = function(k) 10 + rpois(k, 5), arms = 2,
           allocation = "cluster", covariates = list(age = function(n) round(rnorm(n, 60, 10))))
#>      id cluster       arm age
#> 1     1       1   control  61
#> 2     2       1   control  40
#> 3     3       1   control  66
#> 4     4       1   control  59
#> 5     5       1   control  58
#> 6     6       1   control  45
#> 7     7       1   control  55
#> 8     8       1   control  64
#> 9     9       1   control  74
#> 10   10       1   control  59
#> 11   11       1   control  64
#> 12   12       1   control  59
#> 13   13       1   control  46
#> 14   14       1   control  56
#> 15   15       2 treatment  56
#> 16   16       2 treatment  59
#> 17   17       2 treatment  71
#> 18   18       2 treatment  68
#> 19   19       2 treatment  58
#> 20   20       2 treatment  57
#> 21   21       2 treatment  67
#> 22   22       2 treatment  66
#> 23   23       2 treatment  53
#> 24   24       2 treatment  53
#> 25   25       2 treatment  64
#> 26   26       2 treatment  68
#> 27   27       2 treatment  59
#> 28   28       2 treatment  69
#> 29   29       3   control  64
#> 30   30       3   control  54
#> 31   31       3   control  63
#> 32   32       3   control  49
#> 33   33       3   control  74
#> 34   34       3   control  80
#> 35   35       3   control  56
#> 36   36       3   control  50
#> 37   37       3   control  66
#> 38   38       3   control  59
#> 39   39       3   control  84
#> 40   40       3   control  60
#> 41   41       3   control  67
#> 42   42       3   control  60
#> 43   43       3   control  53
#> 44   44       4 treatment  62
#> 45   45       4 treatment  42
#> 46   46       4 treatment  75
#> 47   47       4 treatment  62
#> 48   48       4 treatment  82
#> 49   49       4 treatment  65
#> 50   50       4 treatment  53
#> 51   51       4 treatment  66
#> 52   52       4 treatment  51
#> 53   53       4 treatment  47
#> 54   54       4 treatment  63
#> 55   55       4 treatment  56
#> 56   56       4 treatment  60
#> 57   57       4 treatment  61
#> 58   58       4 treatment  54
#> 59   59       4 treatment  54
#> 60   60       4 treatment  59
#> 61   61       4 treatment  72
#> 62   62       5 treatment  45
#> 63   63       5 treatment  66
#> 64   64       5 treatment  63
#> 65   65       5 treatment  71
#> 66   66       5 treatment  57
#> 67   67       5 treatment  64
#> 68   68       5 treatment  63
#> 69   69       5 treatment  55
#> 70   70       5 treatment  72
#> 71   71       5 treatment  72
#> 72   72       5 treatment  67
#> 73   73       5 treatment  76
#> 74   74       5 treatment  66
#> 75   75       6 treatment  47
#> 76   76       6 treatment  54
#> 77   77       6 treatment  48
#> 78   78       6 treatment  55
#> 79   79       6 treatment  54
#> 80   80       6 treatment  60
#> 81   81       6 treatment  51
#> 82   82       6 treatment  62
#> 83   83       6 treatment  53
#> 84   84       6 treatment  78
#> 85   85       6 treatment  67
#> 86   86       6 treatment  69
#> 87   87       6 treatment  64
#> 88   88       6 treatment  77
#> 89   89       6 treatment  54
#> 90   90       6 treatment  55
#> 91   91       6 treatment  74
#> 92   92       6 treatment  53
#> 93   93       7 treatment  58
#> 94   94       7 treatment  56
#> 95   95       7 treatment  57
#> 96   96       7 treatment  57
#> 97   97       7 treatment  65
#> 98   98       7 treatment  58
#> 99   99       7 treatment  55
#> 100 100       7 treatment  73
#> 101 101       7 treatment  58
#> 102 102       7 treatment  58
#> 103 103       7 treatment  59
#> 104 104       7 treatment  67
#> 105 105       7 treatment  59
#> 106 106       7 treatment  60
#> 107 107       7 treatment  53
#> 108 108       7 treatment  57
#> 109 109       7 treatment  61
#> 110 110       7 treatment  54
#> 111 111       7 treatment  65
#> 112 112       8 treatment  45
#> 113 113       8 treatment  63
#> 114 114       8 treatment  45
#> 115 115       8 treatment  57
#> 116 116       8 treatment  55
#> 117 117       8 treatment  53
#> 118 118       8 treatment  59
#> 119 119       8 treatment  41
#> 120 120       8 treatment  72
#> 121 121       8 treatment  43
#> 122 122       8 treatment  55
#> 123 123       8 treatment  49
#> 124 124       8 treatment  52
#> 125 125       8 treatment  81
#> 126 126       8 treatment  60
#> 127 127       8 treatment  47
#> 128 128       9   control  44
#> 129 129       9   control  65
#> 130 130       9   control  60
#> 131 131       9   control  57
#> 132 132       9   control  51
#> 133 133       9   control  45
#> 134 134       9   control  49
#> 135 135       9   control  70
#> 136 136       9   control  54
#> 137 137       9   control  46
#> 138 138       9   control  79
#> 139 139       9   control  64
#> 140 140       9   control  58
#> 141 141       9   control  71
#> 142 142       9   control  69
#> 143 143       9   control  54
#> 144 144      10   control  82
#> 145 145      10   control  57
#> 146 146      10   control  46
#> 147 147      10   control  59
#> 148 148      10   control  62
#> 149 149      10   control  83
#> 150 150      10   control  61
#> 151 151      10   control  65
#> 152 152      10   control  59
#> 153 153      10   control  57
#> 154 154      10   control  60
#> 155 155      10   control  68
#> 156 156      11 treatment  81
#> 157 157      11 treatment  70
#> 158 158      11 treatment  72
#> 159 159      11 treatment  48
#> 160 160      11 treatment  70
#> 161 161      11 treatment  62
#> 162 162      11 treatment  45
#> 163 163      11 treatment  65
#> 164 164      11 treatment  58
#> 165 165      11 treatment  75
#> 166 166      11 treatment  52
#> 167 167      11 treatment  56
#> 168 168      11 treatment  51
#> 169 169      12   control  58
#> 170 170      12   control  64
#> 171 171      12   control  53
#> 172 172      12   control  68
#> 173 173      12   control  48
#> 174 174      12   control  50
#> 175 175      12   control  74
#> 176 176      12   control  50
#> 177 177      12   control  64
#> 178 178      12   control  56
#> 179 179      12   control  64
#> 180 180      12   control  77
#> 181 181      12   control  76
#> 182 182      13   control  57
#> 183 183      13   control  37
#> 184 184      13   control  85
#> 185 185      13   control  67
#> 186 186      13   control  65
#> 187 187      13   control  60
#> 188 188      13   control  65
#> 189 189      13   control  58
#> 190 190      13   control  64
#> 191 191      13   control  56
#> 192 192      13   control  46
#> 193 193      13   control  70
#> 194 194      13   control  75
#> 195 195      13   control  57
#> 196 196      13   control  47
#> 197 197      13   control  66
#> 198 198      14   control  60
#> 199 199      14   control  43
#> 200 200      14   control  60
#> 201 201      14   control  54
#> 202 202      14   control  57
#> 203 203      14   control  48
#> 204 204      14   control  78
#> 205 205      14   control  57
#> 206 206      14   control  44
#> 207 207      14   control  62
#> 208 208      14   control  63
#> 209 209      14   control  50
#> 210 210      14   control  31
#> 211 211      14   control  54
#> 212 212      15   control  66
#> 213 213      15   control  59
#> 214 214      15   control  59
#> 215 215      15   control  66
#> 216 216      15   control  48
#> 217 217      15   control  71
#> 218 218      15   control  60
#> 219 219      15   control  67
#> 220 220      15   control  70
#> 221 221      15   control  62
#> 222 222      15   control  51
#> 223 223      15   control  72
#> 224 224      15   control  40
#> 225 225      15   control  55
#> 226 226      15   control  57
#> 227 227      15   control  58
#> 228 228      15   control  70
#> 229 229      16 treatment  61
#> 230 230      16 treatment  64
#> 231 231      16 treatment  59
#> 232 232      16 treatment  58
#> 233 233      16 treatment  67
#> 234 234      16 treatment  71
#> 235 235      16 treatment  36
#> 236 236      16 treatment  66
#> 237 237      16 treatment  64
#> 238 238      16 treatment  56
#> 239 239      16 treatment  70
#> 240 240      16 treatment  56
#> 241 241      16 treatment  57
#> 242 242      16 treatment  69
#> 243 243      16 treatment  77
#> 244 244      17 treatment  63
#> 245 245      17 treatment  56
#> 246 246      17 treatment  48
#> 247 247      17 treatment  57
#> 248 248      17 treatment  51
#> 249 249      17 treatment  57
#> 250 250      17 treatment  64
#> 251 251      17 treatment  51
#> 252 252      17 treatment  86
#> 253 253      17 treatment  62
#> 254 254      17 treatment  71
#> 255 255      17 treatment  37
#> 256 256      17 treatment  67
#> 257 257      17 treatment  47
#> 258 258      17 treatment  69
#> 259 259      17 treatment  64
#> 260 260      18   control  56
#> 261 261      18   control  73
#> 262 262      18   control  53
#> 263 263      18   control  54
#> 264 264      18   control  50
#> 265 265      18   control  53
#> 266 266      18   control  69
#> 267 267      18   control  64
#> 268 268      18   control  70
#> 269 269      18   control  56
#> 270 270      18   control  64
#> 271 271      18   control  62
#> 272 272      18   control  46
#> 273 273      18   control  78
#> 274 274      18   control  61
#> 275 275      18   control  68
#> 276 276      18   control  70
#> 277 277      18   control  59
#> 278 278      18   control  57
#> 279 279      18   control  69
#> 280 280      18   control  50
#> 281 281      19 treatment  80
#> 282 282      19 treatment  56
#> 283 283      19 treatment  77
#> 284 284      19 treatment  75
#> 285 285      19 treatment  61
#> 286 286      19 treatment  66
#> 287 287      19 treatment  50
#> 288 288      19 treatment  63
#> 289 289      19 treatment  70
#> 290 290      19 treatment  61
#> 291 291      19 treatment  55
#> 292 292      19 treatment  53
#> 293 293      19 treatment  60
#> 294 294      19 treatment  71
#> 295 295      20   control  55
#> 296 296      20   control  59
#> 297 297      20   control  47
#> 298 298      20   control  65
#> 299 299      20   control  73
#> 300 300      20   control  75
#> 301 301      20   control  68
#> 302 302      20   control  41
#> 303 303      20   control  65
#> 304 304      20   control  65
#> 305 305      20   control  56
#> 306 306      20   control  62
#> 307 307      20   control  51
#> 308 308      20   control  67
#> 309 309      20   control  57
#> 310 310      20   control  44
#> 311 311      20   control  56
# a longitudinal trial: 100 patients randomized 2:1, four visits, 10% dropout per visit
reg_design(n = 100, times = 0:3, arms = c("placebo", "drug"), ratio = c(1, 2), dropout = 0.1)
#>      id     arm time
#> 1     1 placebo    0
#> 2     1 placebo    1
#> 3     1 placebo    2
#> 4     1 placebo    3
#> 5     2    drug    0
#> 6     2    drug    1
#> 7     2    drug    2
#> 8     2    drug    3
#> 9     3    drug    0
#> 10    3    drug    1
#> 11    3    drug    2
#> 12    3    drug    3
#> 13    4    drug    0
#> 14    4    drug    1
#> 15    4    drug    2
#> 16    4    drug    3
#> 17    5 placebo    0
#> 18    5 placebo    1
#> 19    5 placebo    2
#> 20    5 placebo    3
#> 21    6    drug    0
#> 22    6    drug    1
#> 23    6    drug    2
#> 24    6    drug    3
#> 25    7 placebo    0
#> 26    7 placebo    1
#> 27    7 placebo    2
#> 28    7 placebo    3
#> 29    8    drug    0
#> 30    8    drug    1
#> 31    8    drug    2
#> 32    8    drug    3
#> 33    9    drug    0
#> 34    9    drug    1
#> 35    9    drug    2
#> 36    9    drug    3
#> 37   10    drug    0
#> 38   11    drug    0
#> 39   11    drug    1
#> 40   11    drug    2
#> 41   11    drug    3
#> 42   12    drug    0
#> 43   12    drug    1
#> 44   12    drug    2
#> 45   12    drug    3
#> 46   13    drug    0
#> 47   13    drug    1
#> 48   13    drug    2
#> 49   13    drug    3
#> 50   14 placebo    0
#> 51   14 placebo    1
#> 52   14 placebo    2
#> 53   14 placebo    3
#> 54   15 placebo    0
#> 55   15 placebo    1
#> 56   15 placebo    2
#> 57   15 placebo    3
#> 58   16    drug    0
#> 59   16    drug    1
#> 60   17 placebo    0
#> 61   17 placebo    1
#> 62   17 placebo    2
#> 63   17 placebo    3
#> 64   18    drug    0
#> 65   18    drug    1
#> 66   18    drug    2
#> 67   18    drug    3
#> 68   19    drug    0
#> 69   19    drug    1
#> 70   19    drug    2
#> 71   19    drug    3
#> 72   20    drug    0
#> 73   21    drug    0
#> 74   21    drug    1
#> 75   21    drug    2
#> 76   21    drug    3
#> 77   22    drug    0
#> 78   22    drug    1
#> 79   22    drug    2
#> 80   22    drug    3
#> 81   23    drug    0
#> 82   23    drug    1
#> 83   23    drug    2
#> 84   23    drug    3
#> 85   24    drug    0
#> 86   24    drug    1
#> 87   25    drug    0
#> 88   25    drug    1
#> 89   25    drug    2
#> 90   25    drug    3
#> 91   26    drug    0
#> 92   27    drug    0
#> 93   27    drug    1
#> 94   27    drug    2
#> 95   27    drug    3
#> 96   28 placebo    0
#> 97   28 placebo    1
#> 98   28 placebo    2
#> 99   28 placebo    3
#> 100  29 placebo    0
#> 101  30    drug    0
#> 102  30    drug    1
#> 103  30    drug    2
#> 104  30    drug    3
#> 105  31    drug    0
#> 106  31    drug    1
#> 107  31    drug    2
#> 108  31    drug    3
#> 109  32    drug    0
#> 110  32    drug    1
#> 111  32    drug    2
#> 112  32    drug    3
#> 113  33    drug    0
#> 114  33    drug    1
#> 115  34    drug    0
#> 116  35    drug    0
#> 117  35    drug    1
#> 118  35    drug    2
#> 119  35    drug    3
#> 120  36 placebo    0
#> 121  36 placebo    1
#> 122  36 placebo    2
#> 123  36 placebo    3
#> 124  37    drug    0
#> 125  38 placebo    0
#> 126  39    drug    0
#> 127  39    drug    1
#> 128  39    drug    2
#> 129  39    drug    3
#> 130  40 placebo    0
#> 131  40 placebo    1
#> 132  40 placebo    2
#> 133  40 placebo    3
#> 134  41    drug    0
#> 135  41    drug    1
#> 136  41    drug    2
#> 137  41    drug    3
#> 138  42 placebo    0
#> 139  42 placebo    1
#> 140  42 placebo    2
#> 141  42 placebo    3
#> 142  43 placebo    0
#> 143  44    drug    0
#> 144  44    drug    1
#> 145  44    drug    2
#> 146  44    drug    3
#> 147  45    drug    0
#> 148  45    drug    1
#> 149  45    drug    2
#> 150  46    drug    0
#> 151  46    drug    1
#> 152  46    drug    2
#> 153  46    drug    3
#> 154  47    drug    0
#> 155  47    drug    1
#> 156  47    drug    2
#> 157  47    drug    3
#> 158  48 placebo    0
#> 159  48 placebo    1
#> 160  48 placebo    2
#> 161  48 placebo    3
#> 162  49 placebo    0
#> 163  50    drug    0
#> 164  50    drug    1
#> 165  51 placebo    0
#> 166  51 placebo    1
#> 167  51 placebo    2
#> 168  52    drug    0
#> 169  52    drug    1
#> 170  52    drug    2
#> 171  52    drug    3
#> 172  53    drug    0
#> 173  53    drug    1
#> 174  53    drug    2
#> 175  53    drug    3
#> 176  54    drug    0
#> 177  54    drug    1
#> 178  54    drug    2
#> 179  54    drug    3
#> 180  55    drug    0
#> 181  55    drug    1
#> 182  55    drug    2
#> 183  55    drug    3
#> 184  56    drug    0
#> 185  56    drug    1
#> 186  56    drug    2
#> 187  56    drug    3
#> 188  57 placebo    0
#> 189  57 placebo    1
#> 190  57 placebo    2
#> 191  58    drug    0
#> 192  58    drug    1
#> 193  58    drug    2
#> 194  58    drug    3
#> 195  59    drug    0
#> 196  59    drug    1
#> 197  59    drug    2
#> 198  59    drug    3
#> 199  60    drug    0
#> 200  60    drug    1
#> 201  60    drug    2
#> 202  60    drug    3
#> 203  61    drug    0
#> 204  61    drug    1
#> 205  61    drug    2
#> 206  61    drug    3
#> 207  62 placebo    0
#> 208  62 placebo    1
#> 209  62 placebo    2
#> 210  62 placebo    3
#> 211  63 placebo    0
#> 212  63 placebo    1
#> 213  63 placebo    2
#> 214  63 placebo    3
#> 215  64    drug    0
#> 216  65    drug    0
#> 217  66 placebo    0
#> 218  67 placebo    0
#> 219  68 placebo    0
#> 220  68 placebo    1
#> 221  68 placebo    2
#> 222  68 placebo    3
#> 223  69    drug    0
#> 224  69    drug    1
#> 225  69    drug    2
#> 226  69    drug    3
#> 227  70    drug    0
#> 228  70    drug    1
#> 229  70    drug    2
#> 230  71    drug    0
#> 231  72 placebo    0
#> 232  73    drug    0
#> 233  73    drug    1
#> 234  73    drug    2
#> 235  73    drug    3
#> 236  74 placebo    0
#> 237  74 placebo    1
#> 238  74 placebo    2
#> 239  74 placebo    3
#> 240  75    drug    0
#> 241  75    drug    1
#> 242  75    drug    2
#> 243  75    drug    3
#> 244  76    drug    0
#> 245  76    drug    1
#> 246  76    drug    2
#> 247  76    drug    3
#> 248  77 placebo    0
#> 249  77 placebo    1
#> 250  77 placebo    2
#> 251  77 placebo    3
#> 252  78    drug    0
#> 253  78    drug    1
#> 254  78    drug    2
#> 255  78    drug    3
#> 256  79    drug    0
#> 257  80 placebo    0
#> 258  81    drug    0
#> 259  81    drug    1
#> 260  81    drug    2
#> 261  81    drug    3
#> 262  82    drug    0
#> 263  83    drug    0
#> 264  84 placebo    0
#> 265  84 placebo    1
#> 266  84 placebo    2
#> 267  84 placebo    3
#> 268  85 placebo    0
#> 269  85 placebo    1
#> 270  85 placebo    2
#> 271  85 placebo    3
#> 272  86    drug    0
#> 273  86    drug    1
#> 274  87    drug    0
#> 275  88    drug    0
#> 276  89    drug    0
#> 277  89    drug    1
#> 278  89    drug    2
#> 279  89    drug    3
#> 280  90 placebo    0
#> 281  90 placebo    1
#> 282  90 placebo    2
#> 283  90 placebo    3
#> 284  91    drug    0
#> 285  91    drug    1
#> 286  91    drug    2
#> 287  91    drug    3
#> 288  92 placebo    0
#> 289  92 placebo    1
#> 290  92 placebo    2
#> 291  92 placebo    3
#> 292  93    drug    0
#> 293  93    drug    1
#> 294  93    drug    2
#> 295  93    drug    3
#> 296  94    drug    0
#> 297  94    drug    1
#> 298  95 placebo    0
#> 299  95 placebo    1
#> 300  95 placebo    2
#> 301  95 placebo    3
#> 302  96 placebo    0
#> 303  96 placebo    1
#> 304  96 placebo    2
#> 305  96 placebo    3
#> 306  97    drug    0
#> 307  98 placebo    0
#> 308  98 placebo    1
#> 309  98 placebo    2
#> 310  98 placebo    3
#> 311  99    drug    0
#> 312  99    drug    1
#> 313  99    drug    2
#> 314  99    drug    3
#> 315 100    drug    0
#> 316 100    drug    1
#> 317 100    drug    2
#> 318 100    drug    3
```
