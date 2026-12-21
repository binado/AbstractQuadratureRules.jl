julia := env_var_or_default("JULIA", "julia")

default:
    just --list

instantiate:
    {{julia}} --project=. -e 'using Pkg; Pkg.instantiate()'

test:
    {{julia}} --project=. -e 'using Pkg; Pkg.test()'

docs:
    {{julia}} --project=docs -e 'using Pkg; Pkg.instantiate()'
    {{julia}} --project=docs docs/make.jl

# Format everything in place with Fatou (CI enforces it).
fmt:
    fatou format .

# Fail if any file is not Fatou-formatted (what CI runs).
fmt-check:
    fatou format --check .

# Lint every Julia file with Fatou.
lint:
    fatou lint .

# Apply safe Fatou lint fixes in place (run `just fmt` afterward).
lint-fix:
    fatou lint --fix .
