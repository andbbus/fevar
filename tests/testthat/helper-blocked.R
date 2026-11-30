# Blocked paths for one test: fake folders set through the option, isolated from
# this machine's own configuration (its config file and environment variable).
local_blocked <- function(paths = c("/blocked/share", "~/blocked_vault"), env = parent.frame()) {
  cfg <- withr::local_tempdir(.local_envir = env)
  withr::local_envvar(R_USER_CONFIG_DIR = cfg, FEVAR_BLOCKED_PATHS = "", .local_envir = env)
  withr::local_options(fevar.blocked_paths = paths, .local_envir = env)
  invisible(file.path(tools::R_user_dir("fevar", "config"), "blocked_paths"))
}
