import sys


def run(parser, args):
    from kolach.run.check import format_check_report, run_checks

    report = run_checks(database_dir=args.database_dir, slurm_profile=args.slurm_profile)
    print(format_check_report(report, as_json=args.json))
    if report["exit_code"] != 0:
        sys.exit(report["exit_code"])
