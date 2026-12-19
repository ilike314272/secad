"""The C++ and JavaScript codecs against Google's protobuf runtime, and the schema against protoc."""
import base64
import random
import shutil
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

import common
from google.protobuf import descriptor_pb2
from pgweb import engine, study_pb2 as pb

sys.path.insert(0, str(common.ROOT / "tools"))
import protogen  # noqa: E402


def fill(message, rng):
    """Random values in every field; submessages are never empty, so that presence does not matter."""
    for f in message.DESCRIPTOR.fields:
        def value():
            if f.type == f.TYPE_DOUBLE:
                return rng.choice([-0.0, 1e-320, -1.5, 1e308, float("inf"), rng.uniform(-1e6, 1e6)])
            if f.type == f.TYPE_STRING:
                return rng.choice(["a", "Zürich °C", "電力", "😀" * 50, "x" * 300])
            if f.type == f.TYPE_BOOL:
                return True
            if f.type == f.TYPE_ENUM:
                return rng.choice(f.enum_type.values).number
            return rng.choice([1, 127, 128, 300, 2 ** 28, 2 ** 32 - 1])
        if f.type == f.TYPE_MESSAGE:
            for _ in range(rng.randrange(1, 3) if f.is_repeated else 1):
                fill(getattr(message, f.name).add() if f.is_repeated else getattr(message, f.name), rng)
        elif f.is_repeated:
            getattr(message, f.name).extend(value() for _ in range(rng.randrange(4)))
        else:
            setattr(message, f.name, value())
    return message


class Codec(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        rng = random.Random(0)
        cls.studies = [common.nine_bus(), pb.Study(), *(fill(pb.Study(), rng) for _ in range(40))]

    def test_cpp(self):
        for s in self.studies:
            self.assertEqual(pb.Study.FromString(engine.echo(s.SerializeToString())).run, s.run)
            if s.buses:
                self.assertEqual(pb.Study.FromString(engine.echo(s.SerializeToString())), s)

    def test_javascript(self):
        node = shutil.which("node")
        if not node:
            self.skipTest("node is not installed")
        lines = "\n".join(base64.b64encode(s.SerializeToString()).decode() for s in self.studies)
        out = subprocess.run([node, str(common.ROOT / "tests/echo.mjs")], input=lines, capture_output=True, text=True, check=True).stdout
        self.assertEqual([pb.Study.FromString(base64.b64decode(x)) for x in out.split("\n")[:-1]], self.studies)

    def test_damaged_input_is_refused_not_crashed_on(self):
        rng, good = random.Random(1), common.nine_bus().SerializeToString()
        refused = 0
        for _ in range(20000):
            data = bytearray(good[:rng.randrange(1, 400)])
            for _ in range(rng.randrange(4)):
                data[rng.randrange(len(data))] = rng.randrange(256)
            try:
                engine.echo(bytes(data))
            except engine.EngineError as e:
                self.assertEqual(e.code, engine.INVALID)
                refused += 1
        self.assertGreater(refused, 1000)
        many = b"\x12\x00" * 200_000  # tiny input asking for a huge number of buses
        with self.assertRaises(engine.EngineError):
            engine.echo(many)

    def test_generated_files_are_current(self):
        subprocess.run([sys.executable, str(common.ROOT / "tools/protogen.py"), "--check"], check=True)
        from pgweb import examples
        self.assertEqual((common.ROOT / "apps/web/examples/nine-bus.pgstudy").read_bytes(), examples.nine_bus().SerializeToString(deterministic=True))

    def test_schema_matches_protoc(self):
        if not shutil.which("protoc"):
            self.skipTest("protoc is not on PATH")
        with tempfile.TemporaryDirectory() as d:
            out = Path(d) / "set"
            subprocess.run(["protoc", f"--proto_path={protogen.SOURCE.parent}", f"--descriptor_set_out={out}", protogen.SOURCE.name], check=True)
            [theirs] = descriptor_pb2.FileDescriptorSet.FromString(out.read_bytes()).file
        self.assertEqual(protogen.parse(protogen.SOURCE.read_text(encoding="utf-8")), theirs)


if __name__ == "__main__":
    unittest.main()
