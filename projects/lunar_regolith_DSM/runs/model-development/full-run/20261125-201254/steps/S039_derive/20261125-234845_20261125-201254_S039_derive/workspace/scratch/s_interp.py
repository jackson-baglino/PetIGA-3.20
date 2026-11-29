import sys, os
sys.argv = ["x", "interp"]
exec(open(os.path.join("scratch", "search.py")).read())
