import runpy, sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
runpy.run_path(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'build_choice.py'))
import check
check.check_choice()
