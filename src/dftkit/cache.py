"""Run database: every step's inputs are hashed; finished results are never recomputed."""
import hashlib, json, os, time


class RunCache:
    def __init__(self, path="runs.json"):
        self.path = path
        self.db = json.load(open(path)) if os.path.exists(path) else {}

    @staticmethod
    def key(step_name: str, inputs: dict) -> str:
        return step_name + ":" + hashlib.sha256(json.dumps(inputs, sort_keys=True, default=str).encode()).hexdigest()[:16]

    def get(self, key):
        return self.db.get(key)

    def put(self, key, record: dict):
        record = dict(record, t=time.time()); self.db[key] = record
        json.dump(self.db, open(self.path, "w"), indent=1)
