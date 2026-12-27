from django.contrib import admin

from .models import TIC, EB, DispositionEntry, Origin, Sector, Provenance, EphemerisSource, Ephemeris, Comment, BLS_run, News

#class EBAdmin(admin.ModelAdmin):
#    model = EB
#    filter_horizontal = ('source',)


# Foreign keys to TICs, EBs and ephemerides are autocomplete fields, which look them up by
# TESS ID (the search_fields of their own admins): a drop-down menu would list all of them,
# more than a hundred thousand, and takes half a minute to load.


class EphemerisInline(admin.StackedInline):
    model = Ephemeris
    extra = 0


class TICAdmin(admin.ModelAdmin):
    model = TIC
    inlines = [EphemerisInline]
    ordering = ('-pk',)
    search_fields = ('tess_id',)


class EphemerisAdmin(admin.ModelAdmin):
    autocomplete_fields = ('tic',)
    ordering = ('-pk',)
    search_fields = ('tic__tess_id',)


class CommentAdmin(admin.ModelAdmin):
    autocomplete_fields = ('ephem', 'eb', 'tic')


class BLSRunAdmin(admin.ModelAdmin):
    autocomplete_fields = ('tic',)
    list_select_related = ('tic',)


class HistoryInline(admin.TabularInline):
    # history entries are shared between EBs, so this lists the EB's links to
    # them; it is an audit trail, so it is shown read-only:
    model = EB.history.through
    extra = 0
    can_delete = False
    verbose_name = 'history entry'
    verbose_name_plural = 'history'
    fields = readonly_fields = ('timestamp', 'username', 'description')

    def get_queryset(self, request):
        return super().get_queryset(request).select_related('historyentry').order_by('historyentry__timestamp', 'historyentry__pk')

    def has_add_permission(self, request, obj=None):
        return False

    @admin.display(description='timestamp')
    def timestamp(self, link):
        return link.historyentry.timestamp

    @admin.display(description='username')
    def username(self, link):
        return link.historyentry.username

    @admin.display(description='description')
    def description(self, link):
        return link.historyentry.description


class DispositionInline(admin.TabularInline):
    # the log is only added to, and the disposition of the EB is changed by adding an entry to it:
    model = DispositionEntry
    extra = 0
    fields = ('disposition', 'reason', 'attribution', 'reference', 'user', 'date_added')
    readonly_fields = ('user', 'date_added')

    def get_queryset(self, request):
        return super().get_queryset(request).select_related('user')

    def has_change_permission(self, request, obj=None):
        return False

    def has_delete_permission(self, request, obj=None):
        return False


class EBAdmin(admin.ModelAdmin):
    model = EB
    exclude = ('history',)  # would otherwise list every history entry in the database; shown by HistoryInline
    inlines = [DispositionInline, HistoryInline]
    readonly_fields = ('disposition', 'shared_signal')
    autocomplete_fields = ('tic', 'ephemeris')
    ordering = ('-pk',)
    search_fields = ('tic__tess_id',)
    list_filter = ('disposition', 'release_date')
    list_select_related = ('tic',)
    # list_display = ('ephemerides',)

    def save_model(self, request, obj, form, change):
        # read the old values before saving; many-to-many fields are only
        # saved after this method returns, so their new values come from the form:
        old = EB.objects.get(pk=obj.pk) if change else None
        super().save_model(request, obj, form, change)

        if not change or not form.changed_data:
            return

        changes = []
        for name in form.changed_data:
            if EB._meta.get_field(name).many_to_many:
                before = ', '.join(str(v) for v in getattr(old, name).all()) or 'none'
                after = ', '.join(str(v) for v in form.cleaned_data[name]) or 'none'
            else:
                before, after = getattr(old, name), getattr(obj, name)
            changes.append(f'{name}: {before} -> {after}')

        obj.add_history('changed in admin: ' + '; '.join(changes), username=request.user.get_username())

    def save_formset(self, request, form, formset, change):
        for entry in formset.save(commit=False):
            entry.user = request.user
            entry.save()


class NewsAdmin(admin.ModelAdmin):
    list_display = ('date', 'text', 'published')
    list_filter = ('published',)
    search_fields = ('text',)


admin.site.register(TIC, TICAdmin)
admin.site.register(EB, EBAdmin)
admin.site.register(Sector)
admin.site.register(Provenance)
admin.site.register(Origin)
admin.site.register(EphemerisSource)
admin.site.register(Ephemeris, EphemerisAdmin)
admin.site.register(Comment, CommentAdmin)
admin.site.register(BLS_run, BLSRunAdmin)
admin.site.register(News, NewsAdmin)
