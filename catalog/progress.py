class Progress:
    """
    What a long task (a metadata lookup, a syndication) reports as it works.
    The base class discards the reports, for when nobody is watching;
    jobs.JobProgress records them for the page that started the task.
    """

    def step(self, text, total=None):
        """Starts a unit of work (step), such as 'Downloading the QLP light curves', of `total` items if it counts them."""

    def advance(self, done):
        """Reports `done` items of the current step."""

    def note(self, level, text):
        """Reports something the user should know, such as a retried download; level is 'info', 'success', 'warning' or 'error'."""
