"""Run the manuscript's original Ljubljana inventory or process another city."""
import argparse
from pathlib import Path
import sys


def main():
    parser = argparse.ArgumentParser(description=__doc__,epilog=(
        "Examples: --all reproduces Ljubljana; --section 4.3 checks overlap; "
        "--figure 5 exports LOSO; --city CONFIG applies the indicators to a different input bundle."))
    actions=parser.add_mutually_exclusive_group(required=True)
    for flag in ("check","tables","figures","all"):
        actions.add_argument("--"+flag,action="store_true")
    actions.add_argument("--section",choices=["3.1","3.2","3.3","3.4","3.5","3.6","4.1","4.2","4.3","4.4","4.5"])
    actions.add_argument("--figure",type=int,choices=range(1,9))
    actions.add_argument("--city",type=Path,metavar="CONFIG")
    parser.add_argument("--full-resampling",action="store_true",help="Re-run all original 200-draw scene-subset experiments")
    args=parser.parse_args()
    root=Path(__file__).resolve().parent
    for folder in ("thermal_indicators","robustness","modelling","transect","figures"):
        sys.path.insert(0,str(root/"code"/folder))
    sys.path.insert(0,str(root/"code"))
    try:
        from workflow import execute
        execute(root,args)
    except ModuleNotFoundError as exc:
        parser.exit(2,f"Missing dependency {exc.name!r}. Install requirements.txt in your active environment.\n")
    except (ValueError,FileNotFoundError) as exc:
        parser.exit(2,f"Reproduction stopped: {exc}\n")


if __name__=="__main__":
    main()
