"""
Model builder. Outputs go to antimony_models/{MODEL_NAME}/ and generated/{MODEL_NAME}/.

Two-pool model of cholesterol distribution and turnover in humans
(Nestel, Whyte & Goodman, J Clin Invest 1969;48:982-991, doi:10.1172/JCI106079).
"""
import os
import sys

import AntiGen_paths


from pyantigen.generate.pyantigen import PyAntiGen
from antimony_modules.Cholesterol.two_pool import Cholesterol_TwoPoolModule

# '14C' is the injected cholesterol-4-14C tracer; the unlabeled isotope '' is added by PyAntiGen.
ISOTOPES = ['14C']


def generate_antimony_model(Isotopes=ISOTOPES):
    MODEL_NAME = AntiGen_paths.MODEL_NAME
    model = PyAntiGen(name=MODEL_NAME, isotopes=Isotopes)
    Cholesterol_TwoPoolModule(model, Species='Chol')

    print(f"Reactions generated: {model.counter}")
    print(f"Rules generated: {len(model.rules)}")

    model.generate(__file__, model_name=MODEL_NAME)

    print("\nModel generated successfully.")
    print("Next steps:")
    print(f"  1. Optionally edit parameters in antimony_models/{MODEL_NAME}/{MODEL_NAME}_parameters.csv")
    print(f"  2. From Projects/{MODEL_NAME}/, run: python Model_run.py --simulate Subjects")


def update_antimony_model():
    generate_antimony_model(ISOTOPES)

if __name__ == "__main__":
    update_antimony_model()
