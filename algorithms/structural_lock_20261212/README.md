# Structural source lock supplement

This supplement to [the registered timing panel](../full_panel_timing_20261212) applies only to the structural SO11 competitor. It adds a single omitted mathematical proof file from the same pinned public commit. Source, implementation, task, comparison, affinity rules, stopwatch and counter code are unchanged. The two Python files have identical bytes to the originals. The JSON changes add the proof digest to the authenticated input inventory and update that inventory digest, respectively.

The original structural verifier reads the proof solely for its SHA-256 after the independent source coefficient review, at line 495 of verify.py. The original source checkout omitted this mandatory document. Execution A1 failed there with FileNotFoundError. Every attempt under the incomplete checkout remains disclosed and ineligible. This supplement requires all three cold structural runs to start from new empty directories after its publication, with identical complete construction, independent review, seven corruption tests and all comparisons. Only complete successful runs count. Already registered runs of unrelated implementations continue under the original lock.

~~~sh
python3 -B bootstrap.py /tmp/structural-release
python3 -B measure.py /tmp/structural-release structural SO11 1 0 /tmp/structural-run-1
~~~
