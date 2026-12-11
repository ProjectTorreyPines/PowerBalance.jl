# Power-balance analysis of a shot from the command line:
#   julia --project=<env> analyze_shot.jl shot=<number> data_dir=<dir> save_dir=<dir> [key=value ...]
# The options are listed in the documentation of PowerBalance.options.
import PowerBalance
exit(PowerBalance.main(ARGS))
