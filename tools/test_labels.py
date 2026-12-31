import unittest

from tools.labels import changes


class LabelTests(unittest.TestCase):
    managed = {"design workflow": {"color": "097D76", "description": "Device design"}}
    options = ["--color", "097D76", "--description", "Device design"]

    def test_create_missing(self):
        self.assertEqual(
            list(changes(self.managed, [])),
            [["gh", "label", "create", "design workflow", *self.options]],
        )

    def test_update_description_or_color(self):
        for field in ("color", "description"):
            old = {
                "name": "design workflow",
                **self.managed["design workflow"],
                field: "abcdef",
            }
            self.assertEqual(
                list(changes(self.managed, [old])),
                [["gh", "label", "edit", "design workflow", *self.options]],
            )

    def test_match_name_without_creating_a_duplicate(self):
        old = {"name": "Design Workflow", **self.managed["design workflow"]}
        self.assertEqual(
            list(changes(self.managed, [old])),
            [
                [
                    "gh",
                    "label",
                    "edit",
                    "Design Workflow",
                    "--name",
                    "design workflow",
                    *self.options,
                ]
            ],
        )

    def test_synced_and_unmanaged_labels_do_nothing(self):
        existing = [
            {
                "name": "design workflow",
                "color": "097d76",
                "description": "Device design",
            },
            {"name": "other", "color": "ffffff", "description": None},
        ]
        self.assertEqual(list(changes(self.managed, existing)), [])
